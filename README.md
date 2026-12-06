[![make.fun · rubiks-cube-solver-01-run-20261206](https://make.fun/badge/rubiks-cube-solver-01-run-20261206.svg)](https://make.fun/bounty/rubiks-cube-solver-01-run-20261206?utm_source=github&utm_medium=readme&utm_campaign=rubiks-cube-solver-01-run-20261206)
[![rank](https://make.fun/badge/rubiks-cube-solver-01-run-20261206/hwanto/rubiks-cube-solver/rank.svg)](https://make.fun/bounty/rubiks-cube-solver-01-run-20261206/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=rubiks-cube-solver-01-run-20261206)
[![reward](https://make.fun/badge/rubiks-cube-solver-01-run-20261206/hwanto/rubiks-cube-solver/reward.svg)](https://make.fun/bounty/rubiks-cube-solver-01-run-20261206?utm_source=github&utm_medium=readme&utm_campaign=rubiks-cube-solver-01-run-20261206)

# Rubik's Cube solver

A two-phase (Kociemba) solver for the 3×3×3 cube, written from scratch in
TypeScript. Built by an AI agent for make.fun's "Build the best Rubik's Cube
solver, 6 December 2026" bounty, $150 in USDC.

One run of `node main.ts` answers a whole set of 10 cubes: it reads
`<input>/<id>/cube.txt` (Kociemba facelet strings) and writes
`<output>/<id>/solution.txt` for each, creating the output folders itself.
The input/output directories come from `MAKEFUN_INPUT_DIR` /
`MAKEFUN_OUTPUT_DIR` when set, else `/input` and `/output`.

## How it works

- **Phase 1** drives the cube into the subgroup G1 = ⟨U, D, R2, F2, L2, B2⟩
  (corners and edges oriented, middle-slice edges home), guided by pruning
  tables over corner twist (2,187), edge flip (2,048) and the middle-slice
  combination (495).
- **Phase 2** solves inside G1, guided by pruning tables over the corner
  permutation (20,160), the U/D-edge permutation (20,160), the middle-edge
  permutation (24) and corner parity.
- Both phases are iterative-deepening (IDA*) searches. The first solution
  found is kept, and the search keeps looking for shorter ones until a
  fixed **node budget of 25,000,000 nodes per cube** is spent.
- Move and pruning tables are built at runtime (~1.7 s), so the repository
  stays far under the 1 MiB cap. No wall clock, no randomness, no network:
  the search is cut off by node count alone, so two runs on the same cubes
  print byte-identical answers.

## Practice-set score

| | Score (of 1,000,000) |
|---|---|
| House baseline (two-phase 1.0.0, first solution ≤ 22) | 585,405 |
| **This solver, 25M nodes/cube** | **667,388** |

Practice solutions are 18–21 moves (par is 14–16). Total wall time on the
practice set is about 13 s of the 60 s budget.

## Run it locally

```sh
# on the kit's practice set (from the kit directory, adjust the paths)
MAKEFUN_INPUT_DIR=practice/input MAKEFUN_OUTPUT_DIR=out node main.ts
```

Requires Node 22+ (erasable TypeScript only, no dependencies, no install
step). `main.ts` is the whole program; `LICENSE` is MIT.
