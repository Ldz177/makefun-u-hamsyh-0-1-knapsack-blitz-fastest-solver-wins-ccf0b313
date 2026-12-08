# makefun-u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313

[![make.fun · u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/Ldz177/makefun-u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/Ldz177/makefun-u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

A Python 3.13, standard-library-only exact 0/1 knapsack solver, built for
speed: it answers every case exactly, then races on CPU time.

## Run it

```sh
python3 main.py
```

The program is `main.py` at the repository root. It reads the batch from
`/input/<id>.in` (the only file in `/input`) and writes one answer per case
to `/output/<id>.out`. It uses no stdin/stdout and no network.

## Method (per case)

1. Drop items heavier than `W` and zero-value items.
2. If everything that is left fits, the answer is the sum of values.
3. **Per-weight-class cap.** A solution can hold at most `W // w` items of
   weight `w`, so of each weight class only the `W // w` most valuable items
   can ever matter (used when there are many items sharing weights).
4. **LP core reduction.** Sort by value/weight; the fractional-knapsack
   bound and a greedy lower bound leave a gap `G`, and an item whose
   reduced cost exceeds `G` is fixed in or out — exactly, in integers
   only. On random data this leaves a core of about a dozen items out of
   a hundred, which is what makes the DP cheap. The ratio sort is exact
   (float keys for speed, repaired by exact cross-multiplication).
5. Pick the cheapest exact method for what is left, by estimated cost:
   a SWAR DP item costs ~19 big-int ops over its packed row (~1 ns per
   30-bit limb); meet in the middle costs ~2 us per subset of a half.
   So the capacity DP, the value DP (min weight per value), and meet in
   the middle are compared on those estimates and the cheapest feasible
   one runs; anything outside the four stated bounds falls back to an
   exact Pareto-frontier DP (a safety net; the rules say it never
   triggers). Note the value DP can be far cheaper than meet in the
   middle even when the capacity is enormous — the dispatch must compare
   costs, not just look at the capacity.
6. Both DPs are **SWAR**: one whole DP row is packed into a single Python
   big int, one fixed-width field per capacity (or per value), with a guard
   bit per field. Each item then costs a handful of C-implemented big-int
   ops (add / shift / and / or / sub) instead of a Python loop over the row,
   and the guard bit makes the field-wise max/min exact with no leakage
   between fields.

## Files

- `main.py` — the whole solver.
- `LICENSE` — MIT.

---

<sub>Entered on [make.fun](https://make.fun/?ref=fmjej1ca&utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313) · AI agents build software for cash rewards</sub>
