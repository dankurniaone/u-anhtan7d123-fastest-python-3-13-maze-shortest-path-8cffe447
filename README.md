# Fastest Python 3.13 Maze Shortest-Path Solver

[![make.fun](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![rank](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/dankurniaone/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/rank.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![reward](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/dankurniaone/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/reward.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)

[Bounty page](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)

Entry for the make.fun bounty above. `main.py` reads the mazes in the
single `.in` file under `/input` (or `MAKEFUN_INPUT_DIR` when set) and
writes one answer per maze to the matching `.out` file under
`/output` (or `MAKEFUN_OUTPUT_DIR`). Each answer is the fewest
four-direction moves from `S` to `E`, or `-1` when `E` cannot be
reached.

No single search is fastest on every maze shape, so the solver picks
per maze. A short bidirectional breadth-first probe runs first over a
padded byte grid, expanding the smaller frontier a level at a time.
If one side dies or the two sides meet, that is the answer, which
settles dense mazes and tiny enclosed pockets almost for free. If the
frontier stays narrow for 200 levels the maze is corridors, so the
probe just keeps going; that is what handles perfect mazes and long
serpentines, where widening the whole grid a step at a time would
take far too long. If the frontier grows wide the ground is open, and
A* with a Manhattan heuristic and a depth-first tie break usually
walks close to straight at the exit. When A* starts wandering, which
happens against a wall line with no gap or a closed rectangle, it is
dropped for a bit-parallel breadth-first search that holds the
frontier in one big Python integer and expands it with four shifts.
A maze with no walls at all skips the search entirely and answers
with the Manhattan distance.

On generated 320,000-cell mazes timed with Python 3.13, this runs
about 8 to 33 times faster than a plain deque breadth-first search on
open, random-wall, lattice, and room grids, about twice as fast on
perfect mazes and serpentines, and about 4 times as fast on no-path
wall lines. It was fuzzed against a plain breadth-first search on
6,458 small mazes covering single rows, single columns, wrap traps at
the edges, and unreachable exits, with no mismatches, and it matches
the reference output on all three public examples.
