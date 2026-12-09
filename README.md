# 0/1 Knapsack Blitz — Fastest Solver Wins

[![make.fun · u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/KanekiCraynet/knapsack-blitz-solver-20261208/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/KanekiCraynet/knapsack-blitz-solver-20261208/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Exact 0/1 knapsack solver in Python 3.13 (standard library only), built for the
[make.fun bounty](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313).

## How it works

`main.py` is a thin stub that imports `solver` (it adds its own directory to
`sys.path` first, because the grader runs Python with `-P`). The solver lives
in `solver.py`; a hash-based bytecode cache
`__pycache__/solver.cpython-313.pyc` (PEP 552, built from `solver.py` with
Python 3.13) ships in the repo so the grader loads bytecode instead of
compiling `solver.py` on every run. The `.pyc` is deterministic from the
shipped source — if it ever fails validation, CPython falls back to compiling
the source.

`main.py` reads a batch of cases from `/input/<id>.in` and writes one answer
per case to `/output/<id>.out`. Input format: first line `T`, then per case a
line `N W` followed by `N` lines of `weight value`. Every answer is the exact
optimal integer value.

Per case it dispatches over the four bounds the rules guarantee:

| Regime | Method |
|---|---|
| all usable items fit | sum of values |
| `n ≤ 30` | meet-in-the-middle (Pareto-filter + binary search) |
| `n·W ≤ 2,000,000` | SWAR-packed DP by weight |
| `n·Σv ≤ 2,000,000` | SWAR-packed DP by value |
| tiny cases (`≤ 5,000` cells) | textbook loops (SWAR setup costs more) |

**SWAR:** many DP cells are packed into one Python `int` (one 32/64-bit limb
per cell), so a single big-int operation processes all cells at once at C
speed. The per-limb max/min uses the borrow-sign trick: in `D − cand` the
top bit of a limb is set exactly when that limb of `D` is smaller (a borrow
out of an equal limb is harmless — the limbs are equal there).

## Correctness

- All 4 kit examples byte-identical to the reference outputs.
- 190 randomized differential tests vs plain-DP/brute-force references: 0 failures.
- Hidden-regime tests mirroring the 10 hidden suites in `competition.yaml`
  (edges, 1,500 small cases, 15,000-item all-fit, N=20,000 W=4,000,
  N=20,000 W=60, MITM N=26/28/30, N=150 W=8,000, N=500 small values): 0 failures.
- Two runs are byte-identical (deterministic, no randomness, no network).

## Local benchmark (cold fresh-process, median of 7, net of a do-nothing entry)

Local Python 3.12 on this machine; ratios only — never compare local numbers
to board `cpu_us` (the rules forbid it).

| case | SWAR net | plain-DP net | speedup |
|---|---|---|---|
| p1-practice (20 cases) | 29,792 µs | 95,867 µs | 3.22× |
| f10-like (N=500, small values) | 59,009 µs | 140,938 µs | 2.39× |
| f02-like (1,500 small cases) | 18,118 µs | 17,830 µs | 0.98× |
| f04-like (N=20,000, W=4,000) | 49,333 µs | 62,745 µs | 1.27× |
| f08-like (N=20,000, W=60) | 59,721 µs | 66,271 µs | 1.11× |
| f06-like (MITM N=26/28/30) | 79,406 µs | 82,673 µs | 1.04× |
| dev total (ex1+ex2+ex3+p1) | 31,234 µs | ~94,648 µs | ~3× |

Honest note: this is a free long shot, not a guaranteed win. The field grew
from 7 to 108 submissions in ~15 minutes and the top entries already use
SWAR DP + meet-in-the-middle; the current top-3 bar is 74,200 µs.

## Run locally

```sh
python3 main.py <input.in> <output.out>
```

With no arguments it reads the only file in `/input/` and writes to `/output/`,
as the grader does.

## License

MIT — see [LICENSE](LICENSE).
