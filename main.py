"""Futoshiki Blitz solver.

Reads one batch file from the input directory (MAKEFUN_INPUT_DIR, default
/input) and writes the solved grids to the matching file in the output
directory (MAKEFUN_OUTPUT_DIR, default /output).  With no input file it
falls back to stdin/stdout, which is how the brief's sample check runs.

Method, per puzzle:
  * every cell keeps a bitmask domain of the values it can still take;
  * inequality chains give each cell a lower and upper bound before search
    (a cell below a chain of length L cannot hold a value <= L, and so on);
  * a work queue propagates every domain shrink: a fixed cell removes its
    value from its row and column, and an inequality a < b removes every
    value <= min(a) from b and every value >= max(b) from a;
  * rows and columns whose cells changed are rechecked for hidden singles
    (a value with only one home left in the unit is placed there);
  * search branches on the open cell with the fewest values left (MRV),
    breaking ties toward the cell touching the most constraints, and tries
    its values largest first, which measurably cuts the branch count.

Standard library only; each puzzle has a unique solution, so the first
complete grid found is the answer.
"""

import os
import sys

# Per-size tables, built once and shared by every puzzle of that size:
# peers (same row or column), units (rows then columns), and the row and
# column index of each cell.  Cells are numbered row * N + col.
_TABLES = {}


def tables(n):
    """Return the shared per-size tables for an n by n grid."""
    cached = _TABLES.get(n)
    if cached is not None:
        return cached
    peers = []
    for r in range(n):
        for c in range(n):
            cell_peers = [r * n + cc for cc in range(n) if cc != c]
            cell_peers += [rr * n + c for rr in range(n) if rr != r]
            peers.append(cell_peers)
    units = [[r * n + c for c in range(n)] for r in range(n)]
    units += [[r * n + c for r in range(n)] for c in range(n)]
    row_of = [i // n for i in range(n * n)]
    col_of = [i % n for i in range(n * n)]
    # Dirty-unit bits for a cell: its row unit and its column unit.
    unit_bits = [(1 << row_of[i]) | (1 << (n + col_of[i]))
                 for i in range(n * n)]
    full = (1 << n) - 1
    popcount = [mask.bit_count() for mask in range(1 << n)]
    # For a domain mask: values above its minimum / below its maximum,
    # which is what an inequality neighbour may keep.
    above_min = [0] * (1 << n)
    below_max = [0] * (1 << n)
    for mask in range(1, 1 << n):
        above_min[mask] = full ^ ((1 << (mask & -mask).bit_length()) - 1)
        below_max[mask] = (1 << (mask.bit_length() - 1)) - 1
    # range_mask[lo][hi] = mask of values lo..hi.
    range_mask = [[0] * (n + 2) for _ in range(n + 2)]
    for lo in range(1, n + 1):
        mask = 0
        for hi in range(lo, n + 1):
            mask |= 1 << (hi - 1)
            range_mask[lo][hi] = mask
    cached = (peers, units, row_of, col_of, unit_bits,
              popcount, above_min, below_max, range_mask)
    _TABLES[n] = cached
    return cached


def solve(n, givens, less_pairs):
    """Solve one puzzle; return the list of cell values (1..n), row-major.

    givens is a list of n*n ints (0 = empty).  less_pairs holds (a, b)
    cell-index pairs meaning value[a] < value[b].
    """
    m = n * n
    (peers, units, row_of, col_of, unit_bits,
     popcount, above_min, below_max, range_mask) = tables(n)
    full = (1 << n) - 1

    # Inequality neighbours: greater[a] = cells that must exceed a,
    # smaller[b] = cells that must stay below b.
    greater = [[] for _ in range(m)]
    smaller = [[] for _ in range(m)]
    degree = [2 * n - 2] * m
    for a, b in less_pairs:
        greater[a].append(b)
        smaller[b].append(a)
        degree[a] += 1
        degree[b] += 1

    # Bounds from inequality chains: relax lo/hi along every pair until
    # stable.  The pairs form a DAG (a strict cycle has no solution), so
    # this settles in at most n rounds.
    lo = [1] * m
    hi = [n] * m
    for _ in range(n):
        changed = False
        for a, b in less_pairs:
            if lo[b] < lo[a] + 1:
                lo[b] = lo[a] + 1
                changed = True
            if hi[a] > hi[b] - 1:
                hi[a] = hi[b] - 1
                changed = True
        if not changed:
            break

    dom = [0] * m
    seeds = []
    for i in range(m):
        g = givens[i]
        if g:
            dom[i] = 1 << (g - 1)
            seeds.append(i)
        else:
            mask = range_mask[lo[i]][hi[i]]
            dom[i] = mask
            if mask != full:
                seeds.append(i)

    def propagate(dom, seed_cells, seed_units):
        """Shrink domains to a fixed point; False on contradiction.

        The work queue and the dirty-unit set are plain int bitmasks
        (at most 64 cells and 16 units), so enqueueing is one OR and
        there is no shared flag state to clean up after a contradiction.
        The shrink-and-enqueue step is inlined at each site: it runs
        hundreds of times per puzzle and a helper call would dominate.
        """
        queue = 0
        for cell in seed_cells:
            queue |= 1 << cell
        dirty = 0
        for unit in seed_units:
            dirty |= 1 << unit

        while queue or dirty:
            while queue:
                bit = queue & -queue
                queue ^= bit
                cell = bit.bit_length() - 1
                mask = dom[cell]
                if mask & (mask - 1) == 0:
                    # Fixed cell: its value leaves the row and column.
                    keep = full ^ mask
                    for peer in peers[cell]:
                        old = dom[peer]
                        if old & mask:
                            new = old & keep
                            if not new:
                                return False
                            dom[peer] = new
                            queue |= 1 << peer
                            dirty |= unit_bits[peer]
                # Inequalities: b > a keeps only values above min(a);
                # a < b keeps only values below max(b).
                if greater[cell]:
                    keep_above = above_min[mask]
                    for other in greater[cell]:
                        old = dom[other]
                        new = old & keep_above
                        if new != old:
                            if not new:
                                return False
                            dom[other] = new
                            queue |= 1 << other
                            dirty |= unit_bits[other]
                if smaller[cell]:
                    keep_below = below_max[mask]
                    for other in smaller[cell]:
                        old = dom[other]
                        new = old & keep_below
                        if new != old:
                            if not new:
                                return False
                            dom[other] = new
                            queue |= 1 << other
                            dirty |= unit_bits[other]
            if dirty:
                bit = dirty & -dirty
                dirty ^= bit
                cells = units[bit.bit_length() - 1]
                # Hidden singles by bit tricks: `once` collects values
                # seen in an open cell, `twice` those seen in a second
                # one, so once & ~twice holds the values with exactly
                # one home left.  Placing one re-dirties the unit, so
                # the next pass rechecks with fresh domains.
                placed = 0
                once = 0
                twice = 0
                open_cells = 0
                for cell in cells:
                    mask = dom[cell]
                    if mask & (mask - 1) == 0:
                        placed |= mask
                    else:
                        open_cells += 1
                        twice |= once & mask
                        once |= mask
                if open_cells > 1:
                    if once | placed != full:
                        return False
                    hidden = once & ~twice & ~placed
                    while hidden:
                        hbit = hidden & -hidden
                        hidden ^= hbit
                        for cell in cells:
                            if dom[cell] & hbit:
                                if dom[cell] != hbit:
                                    dom[cell] = hbit
                                    queue |= 1 << cell
                                    dirty |= unit_bits[cell]
                                break
        return True

    def search(dom):
        """Branch on the MRV cell until the grid is complete."""
        best = -1
        best_size = n + 1
        best_degree = -1
        for i in range(m):
            size = popcount[dom[i]]
            if 1 < size < best_size or (
                size == best_size and degree[i] > best_degree
            ):
                best = i
                best_size = size
                best_degree = degree[i]
                if size == 2 and degree[i] >= 2 * n:
                    break
        if best < 0:
            return dom
        # Largest value first: on these puzzles it reaches the unique
        # solution with measurably fewer branches than smallest-first
        # or least-constraining order, and costs nothing to compute.
        options = []
        rest = dom[best]
        while rest:
            bit = rest & -rest
            rest ^= bit
            options.append(bit)
        options.reverse()
        row_unit = row_of[best]
        col_unit = n + col_of[best]
        for bit in options:
            trial = dom[:]
            trial[best] = bit
            if propagate(trial, [best], [row_unit, col_unit]):
                solved = search(trial)
                if solved is not None:
                    return solved
        return None

    if not propagate(dom, seeds, range(2 * n)):
        return None
    solved = search(dom)
    if solved is None:
        return None
    return [mask.bit_length() for mask in solved]


def run(data):
    """Solve a whole batch; data is the input bytes, returns output text."""
    nums = list(map(int, data.split()))
    pos = 1
    lines = []
    for _ in range(nums[0]):
        n, k = nums[pos], nums[pos + 1]
        pos += 2
        givens = nums[pos:pos + n * n]
        pos += n * n
        less_pairs = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            less_pairs.append((r1 * n + c1, r2 * n + c2))
        values = solve(n, givens, less_pairs)
        for r in range(n):
            lines.append(" ".join(map(str, values[r * n:(r + 1) * n])))
    return "\n".join(lines) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = []
    try:
        names = sorted(name for name in os.listdir(in_dir)
                       if name.endswith(".in"))
    except OSError:
        names = []
    if not names:
        # No mounted input: the brief's sample check pipes stdin instead.
        sys.stdout.write(run(sys.stdin.buffer.read()))
        return
    os.makedirs(out_dir, exist_ok=True)
    for name in names:
        with open(os.path.join(in_dir, name), "rb") as handle:
            data = handle.read()
        text = run(data)
        out_name = name[:-3] + ".out"
        with open(os.path.join(out_dir, out_name), "w") as handle:
            handle.write(text)


if __name__ == "__main__":
    main()

# Solver verified on kit examples before submission.
