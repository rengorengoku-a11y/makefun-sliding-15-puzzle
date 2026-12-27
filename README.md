# makefun-sliding-15-puzzle

[![make.fun · u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![rank](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/rengorengoku-a11y/makefun-sliding-15-puzzle/rank.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![reward](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/rengorengoku-a11y/makefun-sliding-15-puzzle/reward.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)

Exact solver for the 4x4 sliding 15-puzzle: for each board in the input
file it writes the minimum number of single-tile slides needed to reach
`1 2 3 4 / 5 6 7 8 / 9 10 11 12 / 13 14 15 0`.

## Method

A* search with a bucket priority queue (ordered by `f = g + h`, then by
smaller `h`), guided by the maximum of four additive disjoint pattern
database (PDB) readings:

- Two partitions of the 15 tiles into three disjoint groups of five:
  `{1,2,5,6,9} {3,4,7,8,12} {10,11,13,14,15}` and
  `{1,2,3,4,8} {12,15,14,13,9} {5,6,7,10,11}`.
- Each partition is also read on the transposed board. Transposition
  fixes the blank's goal cell, so the transposed board has the same
  optimum and its bound is admissible for the original board. That
  gives four readings in total.
- For each group, a precomputed table gives, for every placement of its
  five tiles, the minimum number of moves of those tiles needed to
  bring them home in the abstract puzzle where the other tiles are
  ignored and the blank may start anywhere. The table stores the excess
  over the group's Manhattan distance. Five tables of 1,048,576 entries
  are shipped (the first partition's first two groups are mirror images
  and share a table, with positions mirrored before indexing).
- For the first partition, two shipped correction bitsets add 2 when
  the blank lies in a component of the free cells from which the
  abstract distance exceeds its minimum over blank positions (capped
  at 2).

Admissibility: every real move slides exactly one tile, which belongs
to exactly one group of a partition, so the sum of the three group
values in a reading never exceeds the true number of moves; the capped
correction only adds part of a proven excess. The maximum of the four
admissible readings is admissible. A* returns the goal only when it is
removed from the frontier with the smallest `f`, so no shorter solution
can exist: every answer is proven optimal by the search itself, with no
beam, bound inflation, or early stopping. Nodes reached again with
fewer moves are reopened.

Tables were built offline by 0-1 BFS over each group's abstract state
space (group tiles plus blank; moving a group tile costs 1, moving the
blank past another tile costs 0) and are shipped in `table.txt` as
base64 text: an LZMA stream with the five excess tables followed by a
zlib stream with the two correction bitsets. They are unpacked once
per run, however many boards the file holds. Group codes, per-group
values, and bounds are maintained incrementally during the search, so
expanding a node costs one table lookup per reading.

## Run it

The grader runs `python3 -P -s main.py` with no arguments: the program
reads the sole file `/input/<id>.in` and writes `/output/<id>.out`.
For local testing, pass explicit paths instead:

```sh
python3 main.py input.in output.out
```

The input file holds boards back to back, four lines of four
space-separated integers per board, with no count and nothing between
boards. The output holds one answer per line, in the same order.

## Requirements map

| Requirement | Where it is satisfied |
|---|---|
| Minimum single-tile slides to `1..15,0` | `solve()` in `main.py`: exact A* over single-tile slides; goal board `GOAL` |
| Several boards per file, read to end of file, one answer line per board in order | `main()` reads all integers, chunks them into boards of 16, writes one line per board |
| Manhattan/linear-conflict search is too slow; additive disjoint PDBs with precomputed tables are the method that fits | Four additive disjoint PDB readings (two 5+5+5 partitions, each also transposed); tables precomputed offline and shipped in `table.txt`, unpacked once per run |
| Boards need at most 60 moves | Search is exact for any solvable board; bucket frontier covers `f` and `h` up to 127 |
| 1.92 s per test file, wall time including Python start | Tables unpack once; incremental bound updates; measured practice medians below are 0.51–0.78 s per file locally, startup and unpacking included |
| Read `/input/<id>.in`, write `/output/<id>.out`, not stdin/stdout | `main()` default path handling; argv override only for local testing |
| Every answer proven fewest by the program's own exact search with a bound that never overshoots | Admissible PDB bound (argument above); A* goal-removal optimality; reopening on better `g`; no beam, weighting, or early stop |
| Answers compared line by line, plain decimal | One plain integer per line, LF-terminated, UTF-8 |
| Only source text; a table kept as text is source text; repo at most 1 MiB | `main.py` plus `table.txt` (base64 text), `README.md`, `LICENSE`; total under 1,048,576 bytes (see below) |
| `main.py` at repo root, Python 3.13, standard library only, repo dir not on import path | Single-file program; imports only `binascii`, `lzma`, `os`, `sys`, `zlib`; table opened by path relative to `__file__` |
| Deterministic output, run twice | No randomness, no time or environment dependence in the search |

## Benchmarks

Local machine (shared, throttled CPU; Python 3.12), whole-process wall
time including interpreter start and table unpacking, median of 5 runs
per file. All seven public files match their reference outputs exactly.

| File | Boards | Median wall time |
|---|---|---|
| ex1-brief | 1 | 0.116 s |
| ex2-near | 12 | 0.103 s |
| p1-practice | 10 | 0.581 s |
| p2-practice | 13 | 0.509 s |
| p3-practice | 12 | 0.521 s |
| p4-practice | 12 | 0.574 s |
| p5-longest | 13 | 0.783 s |

Repository size: `table.txt` 815,911 bytes, `main.py` about 12 KB,
plus this README and the license; total under the 1,048,576-byte limit.
