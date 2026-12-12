# makefun-64-maze

[![make.fun · u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![rank](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/eggyjroot/makefun-64-maze/rank.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![reward](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/eggyjroot/makefun-64-maze/reward.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)

Fastest Python solver for the make.fun bounty "64-Maze Blitz:
Fastest Python Solver Wins". The BC hybrid entry combines a slim
bipartite tier with lazy segment-graph adjacency (2,502 bytes,
net -31.3% vs v38 in local duel, fuzz 0 failures). `main.py` reads the batch of
mazes from `/input/<id>.in` and writes the shortest-path
answers to `/output/<id>.out`.

## How it works

The solver is a multi-engine dispatch built around a
stride-(C+1) bitboard representation: each maze row is one
bit-packed integer, so a whole BFS frontier expands with a
handful of big-int shifts and masks instead of per-cell
queue work. On top of that sit several specialized engines,
chosen per maze by cheap structural probes:

- **Bitboard BFS** with in-place frontier updates and
  rebasing for open grids.
- **Segment graph search**: corridor mazes collapse into a
  graph of junctions and segments; a DFS tree walk
  (`segold2`) wins long-answer mazes, while a Dial bucket
  A* (`seg2a`) wins short-answer / many-junction mazes. The
  engine is picked by the measured rule
  `Jr < 0.08 or J < 150 → segold2`, calibrated on a
  1,670-maze set with per-engine timings.
- **Bucket A*** over the bitboard for dense random walls.
- **Bidirectional thin-frontier branch (bib3)** for mazes
  whose frontier stays narrow.
- Offset-based parsing (no per-line splitting in the hot
  path) and `gc` disabled during the run.

Every engine was kept or rejected by interleaved
trimmed-mean benchmarks against the previous version, with
a duplicate-build noise control. Correctness is fuzzed:
4,030 generated mazes across seven families, checked
against an independent brute-force BFS and a Dijkstra
validator, zero failures.
