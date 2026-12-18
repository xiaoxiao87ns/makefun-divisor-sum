# Strategy

## Problem

For each of up to 128 integers X (2 <= X <= 2^62 - 1) output sigma(X),
the sum of all positive divisors, exactly (sigma can exceed 2^64).
Least CPU among entries passing every hidden test wins; each test is
capped at 1.4 s wall including interpreter start. The hidden mix is
mostly primes, smooth numbers, prime powers, squares, strong
pseudoprimes to small bases, Carmichael numbers, numbers where
Pollard rho with x^2 + 1 from 2 fails, and a few hard semiprimes with
both factors above 2^28. So the program must be exact on adversarial
primality cases, must not stall on a single polynomial, and must keep
the common cases (prime, smooth, square) cheap while Pollard-Brent
handles the few hard composites.

## Version 1 (baseline)

Reference-style pipeline: trial division by all 168 primes below 1000,
deterministic Miller-Rabin with the 7-base set
[2, 325, 9375, 28178, 450775, 9780504, 1795265022] (proven for
n < 2^64), Pollard-Brent with gcd batched every 128 steps using
x^2 + 1 from 2 and the next constant on failure, sigma by the product
formula, duplicates cached. Imports limited to `math.gcd` and `os`.

Measured locally (Python 3.12, `python3 -P -s main.py`, best of 5,
wall time including interpreter start; the graders run Python 3.13):

| case | match | v1 min | v1 median |
| --- | --- | --- | --- |
| ex1-example | byte-exact | 58.4 ms | 61.1 ms |
| ex2-edges | byte-exact | 115.3 ms | 117.3 ms |
| p1-practice | byte-exact | 118.7 ms | 119.9 ms |
| p2-full | byte-exact | 125.1 ms | 125.5 ms |

Profiling p2-full in-process (98 ms of sigma work) showed two hard
semiprimes taking 37 ms and 21 ms of Pollard-Brent; everything else
was under 6 ms per number. Interpreter start alone was about 28 ms
locally. Micro-benchmarks that drove version 2:

- Trial-dividing a 62-bit prime by all primes below 1000: 8.0 us.
  One gcd against their primorial (1380 bits): 1.2 us.
- One 62-bit Miller-Rabin `pow(a, d, n)`: about 10.6 us, so 7 bases
  cost about 74 us per large prime; smaller proven base sets help
  smaller cofactors.
- Pollard-Brent inner step with batched product: about 520 ns
  (about 250 ns for the advance-only steps). Collecting differences
  in a list and using `math.prod` was slower (about 1000 ns/step),
  as was `pow(x, 2, n)` for the polynomial step.
- `isqrt` on a 62-bit number: about 0.1 us, cheap enough to test
  every cofactor for being a perfect square.

## Version 2

Changes from version 1, each aimed at a measured cost above:

- Small factors: one gcd against the primorial of the primes below
  1000 (about 1.2 us) replaces trial-dividing by all 168 primes
  (about 8 us). The gcd holds each distinct small prime factor once;
  they are read off the gcd itself, stopping the scan once p * p
  exceeds what is left of the gcd (any remainder is prime), and each
  exponent is then counted in n (for 2, from the low bit). Divisors
  and square roots of a stripped number are already coprime to the
  primorial, so the recursion skips the gcd for them.
- Perfect squares: `isqrt` (about 0.1 us) on every remaining
  cofactor; a square is factored through its root with exponents
  doubled. This turns squares of primes above 2^28, and squares of
  products of two large primes, from a Pollard search into factoring
  the root. A cofactor below 1009^2 with no factor below 1000 is
  prime outright.
- Primality: tiered deterministic Miller-Rabin. Below
  4,759,123,141 the bases [2, 7, 61]; below 1,122,004,669,633
  [2, 13, 23, 1662803]; below 2,152,302,898,747 the first five
  primes; above that the 7-base set proven for n < 2^64. The first
  eleven prime bases alone are not enough below 2^62 (the smallest
  strong pseudoprime to them, 3825123056546413051, is in range and
  is judged composite here), so no tier relies on small prime bases
  beyond its proven bound.
- Pollard-Brent: gcd batched every 256 steps, signed differences in
  the batch product (no `abs`), and the constant and start derived
  deterministically from n by a fixed 64-bit mix, so the walk is not
  x^2 + 1 from 2 (some inputs are crafted to defeat that walk) yet
  output is identical across runs. If a walk collapses (gcd = n even
  after backtracking through the last batch) or exceeds the block
  cap, the next constant and start are tried.

Same local measurement as version 1, best of 7:

| case | match | v1 min | v2 min | v2 median |
| --- | --- | --- | --- | --- |
| ex1-example | byte-exact | 58.4 ms | 46.4 ms | 46.8 ms |
| ex2-edges | byte-exact | 115.3 ms | 79.8 ms | 81.3 ms |
| p1-practice | byte-exact | 118.7 ms | 63.7 ms | 64.3 ms |
| p2-full | byte-exact | 125.1 ms | 98.2 ms | 99.5 ms |
| total | | 417.4 ms | 288.1 ms | |

Part of the Pollard gain on these particular examples is luck of the
derived constants on their hard semiprimes; the primorial gcd, square
shortcut, and tiered bases are systematic. Edge cases checked
separately: 2, 3, 4, 561 (Carmichael), 3215031751 and
341550071728321 (strong pseudoprimes to small bases),
3825123056546413051, 2^61 - 1 (prime), 2^61, 3^39, (2^31 - 1)^2,
2^62 - 1, a semiprime of two primes near 2^31, duplicates, and
N = 1, all against factorisations verified in the test script; plus
every integer from 2 to 2000 and 300 random values below 100000
against brute-force divisor sums.

## Version 3

Pollard-Brent is the remaining dominant cost on hard semiprimes, and
its inner step is two Python-level modular multiplications. Version 3
runs up to four Pollard-Brent walks at once, packed into a single
integer by the Chinese remainder theorem: the packed Y satisfies
Y = y_i (mod n_i) for each walk i, and likewise for the block start
X, the batch product Q, and the constants C, so one packed step
Y = (Y*Y + C) % M, Q = Q*(X - Y) % M (M = product of the active
moduli) advances every walk inside C big-integer arithmetic, and
gcd(Q, n_i) is exactly walk i's batched gcd. Micro-benchmarks of the
packed step: about 460 ns for one 62-bit modulus, 675 ns for two,
962 ns for three, 1224 ns for four, i.e. about 305 ns per walk at
four, against about 520 ns sequential, and the number of steps is
the maximum over the pack rather than the sum. Packs are formed only
from pairwise coprime moduli (CRT needs it; composites sharing a
factor go in different packs); a walk that finds its factor is
removed and the rest repacked into the smaller modulus, so an easy
composite does not slow a hard pack-mate. A packed walk that
collapses (gcd = n_i) or hits the block cap falls back to the
sequential walk with a shifted constant, and any unexpected error
in the packed path falls back the same way, so packing is purely an
optimisation. To collect composites for packing, factorisation
became a shared worklist over all distinct inputs; subfactors of a
split rejoin the worklist. Collecting differences in a list for
`math.prod` was also tried and rejected (about 1000 ns/step).

Local measurements, best of 5-7, wall including interpreter start.
The public examples hold only one or two hard numbers each, so they
barely move; synthetic sets with several hard semiprimes show the
gain (the hidden tests hold up to about 7 numbers with both factors
above 2^28 per test):

| case | v2 min | v3 min |
| --- | --- | --- |
| ex1-example | 46.4 ms | 46.6 ms |
| ex2-edges | 79.8 ms | 77.9 ms |
| p1-practice | 63.7 ms | 63.4 ms |
| p2-full | 98.2 ms | 97.6 ms |
| 7 hard semiprimes (factors near 2^31) | 181.9 ms | 153.4 ms |
| 128 mixed (primes, smooth, 20 hard semiprimes, squares) | 539.9 ms | 462.0 ms |
| 6 semiprimes sharing a common factor | 223.6 ms | 225.1 ms |
| 64 products of three medium primes | 48.3 ms | 48.3 ms |

All outputs byte-identical between versions. Further validation:
1536 random values in 12 batches of 128 (uniform below 2^62, small,
smooth, products of two numbers below 2^31, squares, cubes) gave
identical output from v2 and v3 and identical bytes across repeated
v3 runs; the edge-case and brute-force checks from version 2 still
pass.

## Correctness summary

- Every X is factored completely: small factors below 1000 by the
  primorial gcd, squares through their root, primes by deterministic
  Miller-Rabin base sets proven for their ranges (the 7-base set is
  proven for all n < 2^64, and X < 2^62), and other composites by
  Pollard-Brent, whose returned divisor is always a genuine
  nontrivial divisor (1 < d < n and d divides n, by the gcd), with
  further constants tried if a walk collapses. Recursion ends at
  primes or at cofactors below 1009^2 with no factor below 1000,
  which are prime.
- Sigma is the exact product formula in arbitrary precision, so
  sums past 2^63 and 2^64 are exact.
- Constants and starts are fixed functions of n, so output bytes are
  identical across runs; duplicates are answered from the same
  factorisation.
- Imports are `math` (`gcd`, `isqrt`) and `os` only; input is the
  sole `.in` file in `$MAKEFUN_INPUT_DIR` (default `/input`), output
  the matching `.out` in `$MAKEFUN_OUTPUT_DIR` (default `/output`,
  created if needed), one plain decimal answer per line in input
  order.
