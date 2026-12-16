"""Sum of divisors sigma(X) for up to 128 integers X < 2^62.

Strategy, cheapest first:
  * strip prime factors up to 100 (2s via trailing-zero count),
  * perfect-square / perfect-cube checks (isqrt / cbrt, both C speed),
    which dispose of large prime squares without any rho work,
  * deterministic Miller-Rabin for < 2^64 (size-adaptive base sets),
  * Pollard-Brent rho for the remaining composites, with a Pollard p-1
    stage (B1 = 1000, then 8000) injected once rho has shown the
    smallest factor is not tiny: one C-speed pow() then splits roughly
    a third of balanced semiprimes whose smaller prime is near 2^31,
    because p-1 is 8000-smooth that often.
Answers are exact Python integers, so sums past 2^64 are fine.
"""

import os
from math import cbrt, gcd, isqrt

# Odd primes up to 100, each paired with its square for the trial loop.
_SMALL = (
    (3, 9), (5, 25), (7, 49), (11, 121), (13, 169), (17, 289),
    (19, 361), (23, 529), (29, 841), (31, 961), (37, 1369),
    (41, 1681), (43, 1849), (47, 2209), (53, 2809), (59, 3481),
    (61, 3721), (67, 4489), (71, 5041), (73, 5329), (79, 6241),
    (83, 6889), (89, 7921), (97, 9409),
)

# Deterministic Miller-Rabin base sets.  Below 2152302898747 the first
# five prime bases decide primality, below 3474749660383 the first six
# (smallest strong pseudoprimes to those sets are exactly those bounds);
# the seven-base set decides every integer below 2^64.
_BASES_SMALL = (2, 3, 5, 7, 11)
_BASES_MID = (2, 3, 5, 7, 11, 13)
_BASES_FULL = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

_p1_exponents = None


def _is_prime(n):
    """Deterministic primality for odd n > 100 with no factor <= 100."""
    if n < 2152302898747:
        bases = _BASES_SMALL
    elif n < 3474749660383:
        bases = _BASES_MID
    else:
        bases = _BASES_FULL
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _build_p1_exponents():
    """lcm(1..B) for B in (200, 1000, 3000, 8000), plus the 1000->8000 ratio.

    lcm(1..B) is the product of the prime powers p^e <= B, so one sieve
    up to 8000 builds all four exponents at once.
    """
    global _p1_exponents
    limit = 8000
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, 90):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * ((limit - i * i) // i + 1)
    e200 = e1000 = e3000 = e8000 = 1
    for p in range(2, limit + 1):
        if not sieve[p]:
            continue
        pe = p
        while pe * p <= limit:
            pe *= p
        # pe is the largest power of p not exceeding 8000; the exponent
        # for a smaller bound uses the largest power not exceeding it.
        q = pe
        while q > 3000:
            q //= p
        e3000 *= q
        while q > 1000:
            q //= p
        e1000 *= q
        while q > 200:
            q //= p
        e200 *= q
        e8000 *= pe
    _p1_exponents = (e200, e1000, e3000, e8000, e8000 // e1000)
    return _p1_exponents


def _p_minus_1(n):
    """Try to split n by Pollard p-1; return a nontrivial factor or 1.

    Stage B1=1000 first (cheap pow, catches the smoothest p-1), then
    raise the result to reach B1=8000.  A gcd of n means every prime
    factor's p-1 was smooth at that bound, so retry at a smaller bound
    where hopefully only one of them still is.
    """
    e200, e1000, e3000, _e8000, ratio = _p1_exponents or _build_p1_exponents()
    a = pow(2, e1000, n)
    g = gcd(a - 1, n)
    if g == n:
        g = gcd(pow(2, e200, n) - 1, n)
        return g if 1 < g < n else 1
    if g > 1:
        return g
    g = gcd(pow(a, ratio, n) - 1, n)
    if g == n:
        g = gcd(pow(2, e3000, n) - 1, n)
        return g if 1 < g < n else 1
    return g


def _rho(n):
    """A nontrivial factor of composite n via Pollard-Brent.

    The polynomial constant and start are derived from n itself, so
    numbers crafted to stall x^2+1 from 2 are ordinary here; if a cycle
    still closes without a factor, retry with the next constant.
    Once the Brent block reaches 1024 without a factor (smallest factor
    almost certainly above ~10^6) and n is large enough that rho could
    still have far to go, spend one p-1 attempt before continuing with
    the rho state intact.
    """
    c = 12345 + ((n >> 17) % 100000)
    y = 2 + (n & 255)
    p1_tried = False
    while True:
        r = 1
        g = 1
        x = y
        ys = y
        while g == 1:
            if r == 1024 and not p1_tried and n.bit_length() >= 52:
                p1_tried = True
                g = _p_minus_1(n)
                if g > 1:
                    return g
                g = 1
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                lim = 256 if r - k > 256 else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 256
            r <<= 1
        if g < n:
            return g
        # Batch product caught every factor at once: walk the last
        # batch one step at a time to isolate a single factor.
        while True:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
            if g > 1:
                break
        if g < n:
            return g
        # Cycle closed with no factor for this constant; try the next.
        c += 1
        y += 1


def _sigma(x):
    """Exact sum of all positive divisors of x."""
    fac = {}
    n = x
    e = (n & -n).bit_length() - 1
    if e:
        fac[2] = e
        n >>= e
    for p, pp in _SMALL:
        if pp > n:
            break
        if n % p == 0:
            e = 1
            n //= p
            while n % p == 0:
                n //= p
                e += 1
            fac[p] = e
            if n == 1:
                break
    if n >= 9409:
        # Residual has no prime factor <= 100; factor it on the stack.
        stack = [(n, 1)]
        while stack:
            n, mult = stack.pop()
            if n == 1:
                continue
            root = isqrt(n)
            if root * root == n:
                stack.append((root, mult * 2))
                continue
            t = round(cbrt(n))
            if t * t * t == n:
                stack.append((t, mult * 3))
                continue
            if _is_prime(n):
                fac[n] = fac.get(n, 0) + mult
                continue
            g = _rho(n)
            stack.append((g, mult))
            stack.append((n // g, mult))
    elif n > 1:
        # Trial loop broke because p*p exceeded the residual: prime.
        fac[n] = fac.get(n, 0) + 1
    total = 1
    for p, e in fac.items():
        # 1 + p + ... + p^e, exact at any size.
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    cache = {}
    answers = []
    for token in data[1:1 + count]:
        x = int(token)
        ans = cache.get(x)
        if ans is None:
            ans = _sigma(x)
            cache[x] = ans
        answers.append(str(ans))
    os.makedirs(out_dir, exist_ok=True)
    out_name = name.rsplit(".", 1)[0] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers))
        fh.write("\n")


if __name__ == "__main__":
    main()
