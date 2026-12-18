# Divisor Sum Sprint: Fastest Python

[![make.fun bounty](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/xiaoxiao87ns/makefun-divisor-sum/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/xiaoxiao87ns/makefun-divisor-sum/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

An entry for the make.fun bounty "Divisor Sum Sprint: Fastest Python":
given up to 128 integers X with 2 <= X <= 2^62 - 1, write sigma(X), the
exact sum of all positive divisors of each X, one per line. Among
entries that pass every hidden test, the least CPU time wins.

## How it works

`main.py` (Python 3.13, standard library only) reads the sole `.in`
file in `$MAKEFUN_INPUT_DIR` (default `/input`) and writes the matching
`.out` file in `$MAKEFUN_OUTPUT_DIR` (default `/output`). Each X is
factored exactly and sigma is computed from the factorisation with the
product formula sigma(prod p^e) = prod (p^(e+1) - 1) / (p - 1), in
arbitrary precision, so sums above 2^64 stay exact. Duplicate inputs
are answered from a cache. The factorisation pipeline is:

- small prime factors below 1000 are stripped in one shot with a
  primorial gcd, then extracted from the gcd itself;
- perfect squares are detected with `isqrt` and factored through
  their root, with exponents doubled;
- primality is decided by deterministic Miller-Rabin base sets proven
  for the size of the number (the 7-base set
  [2, 325, 9375, 28178, 450775, 9780504, 1795265022] above
  2,152,302,898,747, which is deterministic for all n < 2^64, and
  smaller proven sets below that), so strong pseudoprimes to small
  bases and Carmichael numbers are still judged composite;
- remaining composites are split with Pollard's rho in Brent's form,
  batched gcd every 256 steps, with the polynomial constant and start
  derived deterministically from n (so numbers crafted to defeat
  x^2 + 1 from 2 do not stall it) and further constants tried on
  failure. Up to four coprime composites are split in lockstep,
  their walks packed into one integer by the Chinese remainder
  theorem so a single big-integer step advances every walk; a walk
  that finishes is removed and the rest repacked, and any packed
  failure falls back to the sequential walk. Output is therefore
  identical across runs.

See [docs/strategy.md](docs/strategy.md) for the correctness argument,
the version history, and measured timings.

## Local test

Point the program at a directory holding one `.in` file:

```sh
mkdir -p /tmp/in /tmp/out
printf '3\n2\n12\n999999937\n' > /tmp/in/t.in
MAKEFUN_INPUT_DIR=/tmp/in MAKEFUN_OUTPUT_DIR=/tmp/out \
    python3 -P -s main.py
cat /tmp/out/t.out   # 3, 28, 999999938
```

## Layout

- `main.py` — the whole entry; standard library only (`math`, `os`).
- `docs/strategy.md` — approach, correctness, and timing results.
- `.makefun/owner.json` — make.fun owner wallet for this entry.

## License

MIT. See [LICENSE](LICENSE).
