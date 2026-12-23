[![make.fun · u-kin-shikaku-blitz-fastest-exact-solver-wins-f7961ffc](https://make.fun/badge/u-kin-shikaku-blitz-fastest-exact-solver-wins-f7961ffc.svg)](https://make.fun/bounty/u-kin-shikaku-blitz-fastest-exact-solver-wins-f7961ffc?utm_source=github&utm_medium=readme&utm_campaign=u-kin-shikaku-blitz-fastest-exact-solver-wins-f7961ffc)
[![rank](https://make.fun/badge/u-kin-shikaku-blitz-fastest-exact-solver-wins-f7961ffc/stevewhy404/shikaku-blitz/rank.svg)](https://make.fun/bounty/u-kin-shikaku-blitz-fastest-exact-solver-wins-f7961ffc/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-kin-shikaku-blitz-fastest-exact-solver-wins-f7961ffc)
[![reward](https://make.fun/badge/u-kin-shikaku-blitz-fastest-exact-solver-wins-f7961ffc/stevewhy404/shikaku-blitz/reward.svg)](https://make.fun/bounty/u-kin-shikaku-blitz-fastest-exact-solver-wins-f7961ffc?utm_source=github&utm_medium=readme&utm_campaign=u-kin-shikaku-blitz-fastest-exact-solver-wins-f7961ffc)

# Shikaku Blitz: Fastest Exact Solver Wins

`main.py` (Python 3.13, standard library only) reads one Shikaku puzzle
from `/input/<id>.in` — `R C` then `R` rows of clue values (0 for an
empty cell) — and writes the rectangle label of every cell to
`/output/<id>.out`, labels `0` to `K-1` for `K` clues in reading order.
Input/output directories can be overridden with `MAKEFUN_INPUT_DIR` /
`MAKEFUN_OUTPUT_DIR`.

## How it works

Every rectangle that could belong to a clue (each factor pair of its
area, each position containing the clue and no other clue, checked in
O(1) with a 2D prefix sum of clue counts) is precomputed as a Python
integer bitmask over the grid and stored under its top-left corner.
Clues are generated in ascending area order, so each corner's list is
already sorted smallest rectangle first.

The search fills the grid from the first empty cell in reading order.
Any rectangle covering that cell must have its top-left corner exactly
there — extending up or left would cover an already filled cell — so
branching is only over that corner's placements that avoid the
occupied mask, tried smallest first. A deterministic node budget
guards the tail: if a puzzle is hard for this corner order, the search
falls back to Knuth's Algorithm X (DLX) exact cover with one column
per cell, branching on the uncovered cell with the fewest placements
left. Covering every cell exactly once automatically places each
clue's rectangle exactly once, since no other clue's rectangle may
cover a clue cell.
