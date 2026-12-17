"""Divisor Sum Sprint: exact sigma(X) for up to 128 integers below 2^62.

Strategy, tuned for the mix the brief describes (primes, smooth numbers,
prime powers, squares, pseudoprimes and a few hard semiprimes):

* Small factors are stripped in batches: the primes below 1000 are packed
  into chunk products under 2^62, so one gcd per chunk tells whether any
  prime in that chunk divides what is left.  Only a chunk that hits is
  walked prime by prime to pull out exponents.  Smooth numbers are fully
  factored here; large primes cost a couple of dozen gcds, not 168 mods.
* A leftover perfect square is split by integer square root (recursing on
  the root once, doubling exponents) instead of asking Pollard's rho to
  rediscover a prime near 2^31 hiding inside its own square.
* Primality is decided by the seven Miller-Rabin bases known to be exact
  for every integer below 2^64, so strong pseudoprimes and Carmichael
  numbers are never taken for primes.
* Remaining composites get a short Fermat probe (close factor pairs fall
  out in a few steps) and then Pollard's rho in Brent's form with the
  product of differences batched 256 steps between gcds.  If a polynomial
  closes its cycle without a factor, the constant is bumped and the search
  restarts, so no single unlucky x^2 + c can stall a number.
* sigma is assembled from the prime exponents as a product of geometric
  sums in exact Python integers, so answers past 2^64 stay exact.
"""

from math import gcd, isqrt
from os import environ, listdir, makedirs
from os.path import join


def _small_prime_chunks(limit=1000):
    """Primes below `limit`, packed into (product, primes) chunks < 2^62."""
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            sieve[p * p :: p] = b"\x00" * ((limit - p * p) // p + 1)
    chunks = []
    product = 1
    group = []
    for p in range(2, limit + 1):
        if not sieve[p]:
            continue
        if product * p >= 1 << 62:
            chunks.append((product, tuple(group)))
            product = 1
            group = []
        product *= p
        group.append(p)
    if group:
        chunks.append((product, tuple(group)))
    return tuple(chunks)


_CHUNKS = _small_prime_chunks()
# Exact for all n < 2^64 (well-known seven-base set).
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64; n is odd, no small factor."""
    d = n - 1
    s = ((d & -d).bit_length()) - 1
    d >>= s
    for a in _MR_BASES:
        a %= n
        if a == 0:
            continue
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


def _fermat_probe(n, steps=96):
    """Return a factor if n's factors sit close to sqrt(n), else None."""
    a = isqrt(n) + 1
    for _ in range(steps):
        b2 = a * a - n
        b = isqrt(b2)
        if b * b == b2 and a > b:
            return a - b
        a += 1
    return None


def _pollard_brent(n):
    """A nontrivial factor of composite n via Brent's cycle search."""
    c = 1
    while True:
        y = 2
        r = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                take = r - k
                if take > 256:
                    take = 256
                for _ in range(take):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 256
            r <<= 1
            if r > 1 << 24:  # cycle closed uselessly; change polynomial
                g = n
                break
        if g == n:
            # Backtrack through the last batch one step at a time.
            g = 1
            guard = 0
            while g == 1 and guard <= 256:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                guard += 1
        if 1 < g < n:
            return g
        c += 1  # this constant failed on n; try the next one


def _factor_into(n, counts, mult):
    """Add the prime factorization of n (times mult) into counts."""
    while n > 1:
        root = isqrt(n)
        if root * root == n:
            _factor_into(root, counts, mult * 2)
            return
        if _is_prime(n):
            counts[n] = counts.get(n, 0) + mult
            return
        d = _fermat_probe(n) if n > 1 << 40 else None
        if d is None:
            d = _pollard_brent(n)
        _factor_into(d, counts, mult)
        n //= d


def sigma(x):
    """Sum of all positive divisors of x, exact."""
    counts = {}
    n = x
    proven_prime = False
    for product, primes in _CHUNKS:
        if n == 1:
            break
        if primes[0] * primes[0] > n:
            # Every smaller prime was ruled out, so what is left is prime.
            proven_prime = True
            break
        if gcd(n, product) == 1:
            continue
        for p in primes:
            if p * p > n:
                break
            if n % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                counts[p] = e
                if n == 1:
                    break
    if n > 1:
        if proven_prime:
            counts[n] = 1
        else:
            _factor_into(n, counts, 1)
    total = 1
    for p, e in counts.items():
        term = 1
        power = 1
        for _ in range(e):
            power *= p
            term += power
        total *= term
    return total


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = next(f for f in listdir(in_dir) if f.endswith(".in"))
    with open(join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    cache = {}
    lines = []
    for token in data[1 : 1 + count]:
        x = int(token)
        ans = cache.get(x)
        if ans is None:
            ans = cache[x] = sigma(x)
        lines.append(str(ans))
    makedirs(out_dir, exist_ok=True)
    with open(join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


if __name__ == "__main__":
    main()
