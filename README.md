# Divisor Sum Sprint: Fastest Python

![make.fun competition](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)
![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/sagaevil530/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3-entry/rank.svg)
![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/sagaevil530/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3-entry/reward.svg)

Entry for the make.fun competition
[Divisor Sum Sprint: Fastest Python](https://make.fun/competitions/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3):
print sigma(X), the sum of all positive divisors, for up to 128 integers
X below 2^62, as fast as possible in Python 3.13.

## Approach

Cheapest test first, per distinct X (duplicates are cached):

1. Strip prime factors up to 100 (the power of two via a trailing-zero
   count).
2. Perfect-square and perfect-cube checks with `math.isqrt` /
   `math.cbrt`, so large prime squares and cubes never reach rho.
3. Deterministic Miller-Rabin for integers below 2^64, with smaller
   proven base sets for smaller residuals.
4. Pollard-Brent rho (batch gcd every 256 steps, polynomial constant
   derived from n so inputs crafted against x^2+1 are ordinary) for the
   remaining composites, with a Pollard p-1 stage (B1 = 1000, then
   8000) injected once rho has shown the smallest factor is not tiny:
   a single C-speed `pow()` splits roughly a third of balanced
   semiprimes with a factor near 2^31, because p-1 is 8000-smooth
   that often.

Sigma is accumulated as an exact Python integer from the prime
factorisation, so sums beyond 2^64 stay correct.

## Run

The grader runs `python3 -P -s main.py`; the program reads the single
`.in` file in `$MAKEFUN_INPUT_DIR` (default `/input`) and writes the
matching `.out` file in `$MAKEFUN_OUTPUT_DIR` (default `/output`).
