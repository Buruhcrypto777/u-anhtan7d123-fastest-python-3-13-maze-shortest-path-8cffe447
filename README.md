# Fastest Python Maze Shortest-Path Solver

[![make.fun](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme)
[![rank](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/Buruhcrypto777/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/rank.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme)
[![reward](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/Buruhcrypto777/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/reward.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme)

A single-file, standard-library-only solver that reads the one
`/input/<id>.in` file for a run, solves every maze in it (mazes are
separated by exactly one blank line, with no count header), and writes
one answer per line to `/output/<id>.out`: the fewest four-directional
moves from `S` to `E`, or `-1` when the goal cannot be reached. Moves
never wrap around an edge, and mazes are not assumed to have a wall
border, so degenerate shapes such as `1xN` and `Nx1` work too.

## How it works

The search is a bidirectional breadth-first search that expands one
whole level at a time, always growing whichever frontier is currently
smaller. Instead of rebuilding the maze into a padded two-dimensional
grid, the raw bytes are kept flat in a `bytearray` with their newline
separators still in place, plus one padding row above and below. A
newline is neither a free cell nor a visited mark, so it behaves as the
side wall of every row: stepping off the left or right edge lands on a
newline rather than wrapping into the neighbouring row, and the padding
rows absorb steps off the top and bottom. Every neighbour of a cell is
therefore a fixed offset (`-stride`, `+stride`, `-1`, `+1`) with no
bounds checks anywhere in the inner loop.

Visited cells are overwritten in place with a per-side mark, frontiers
are plain lists of flat positions that get recycled between levels, and
no distance array is stored. Each cell is enqueued at most once, so the
work per maze is linear in its size with a small constant.

Correctness of stopping at the first touch: before a level is expanded,
the two visited balls of radii `df` and `db` are disjoint, which forces
`df + db` to be smaller than the true shortest distance `D` (otherwise
some cell of a shortest route would sit in both balls). Expanding one
side by one level and touching the other ball exhibits a route of
length `df + 1 + db`, so that value equals `D` exactly. This holds no
matter which side grows, so expanding the smaller frontier many levels
in a row — including walking a one-cell frontier straight down a long
corridor without list traffic — stays exact. If a frontier runs dry,
that endpoint's whole component was explored without meeting the other
side, and the answer is `-1`.

Two exact shortcuts, both decided by C-speed byte scans, run before the
search: a maze containing no wall at all is answered directly with the
Manhattan distance, as is a maze where `S` and `E` share a row or a
column with no wall between them. Open grids, which are otherwise the
most expensive shape for breadth-first search, collapse to a scan.

## Running

```sh
python3 -P -s main.py
```

That is the whole interface: input is discovered as the single `.in`
file under `/input`, and the matching `.out` file is written under
`/output`. For local experiments only, `MAKEFUN_MAZE_INPUT` and
`MAKEFUN_MAZE_OUTPUT` may name explicit files instead; without them the
default behaviour above is used unchanged.
