# Futoshiki Blitz solver

[![make.fun · u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/wasu-tenan/futoshiki-dec17n/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/wasu-tenan/futoshiki-dec17n/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Fast exact solver for batches of Futoshiki puzzles (N×N Latin square with
inequality clues, 4 ≤ N ≤ 8, up to 32 puzzles per batch), written for the
make.fun bounty above. Python 3.13, standard library only.

## How it works

- Each cell keeps a bitmask domain of the values it can still take.
- Inequality chains bound every cell before search starts: a cell sitting
  below a chain of length L cannot hold a value ≤ L, and symmetrically
  above a chain it cannot hold a value ≥ N−L+1.
- A work queue propagates every domain shrink: a fixed cell removes its
  value from its row and column, and an inequality a < b removes every
  value ≤ min(a) from b and every value ≥ max(b) from a — so bounds travel
  through empty cells, not just filled ones.
- Rows and columns touched by a shrink are rechecked for hidden singles
  (a value with only one home left in the unit), found with bit tricks:
  values seen once versus twice across the unit's open cells.
- Search branches on the open cell with the fewest values left (MRV,
  ties toward the most constrained cell) and tries values
  largest first, which measurably cuts the branch count. Every puzzle has a unique solution, so the
  first complete grid is the answer.

## Run

In grading the program reads the batch from `/input/<id>.in` and writes
the solved grids to `/output/<id>.out` (directories overridable via
`MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR`). Run by hand with no input
file mounted, it reads stdin and writes stdout instead:

```sh
python3 -P -s main.py < sample.txt
```
