"""Exact sigma(X) for up to 128 integers below 2**62, built for speed.

Pipeline per value: strip 2s by bit tricks, strip 3s, strip every other
prime <= 1000 with a handful of C-implemented gcd calls against packed
primorial chunks, then finish the remaining cofactor (all of whose prime
factors exceed 1000) with deterministic Miller-Rabin for < 2**64, a
perfect-square shortcut, and Brent's Pollard Rho with batched gcd.
Sigma is the multiplicative product over prime powers, cached per X.
"""

import os
import sys
from math import gcd, isqrt

_MASK64 = (1 << 64) - 1
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
_CACHE = {}


def _primorial_chunks(limit=1000, cap=1 << 62):
    """Primes in (3, limit] packed into (product, primes) chunks.

    Each product stays below ``cap`` so gcd(rest, product) is a fast
    machine-word-sized C call; one gcd replaces dozens of trial mods.
    """
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            sieve[p * p:limit + 1:p] = b"\x00" * ((limit - p * p) // p + 1)
    chunks = []
    product = 1
    members = []
    for p in range(5, limit + 1):
        if not sieve[p]:
            continue
        if product * p >= cap:
            chunks.append((product, tuple(members)))
            product = 1
            members = []
        product *= p
        members.append(p)
    if members:
        chunks.append((product, tuple(members)))
    return tuple(chunks)


_CHUNKS = _primorial_chunks()


def _is_prime(n):
    """Deterministic Miller-Rabin for n < 2**64 (known 7-base set).

    Callers guarantee n is odd, not divisible by 3, and > 10**6, so no
    small-factor pre-check is needed here.
    """
    d = n - 1
    s = (d & -d).bit_length() - 1  # exponent of 2 in n - 1
    d >>= s
    nm1 = n - 1
    for a in _MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == nm1:
                break
        else:
            return False
    return True


def _splitmix64(z):
    z = (z + 0x9E3779B97F4A7C15) & _MASK64
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & _MASK64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & _MASK64
    return z ^ (z >> 31)


def _rho(n):
    """Brent's Pollard Rho: one nontrivial factor of composite n.

    Differences are accumulated into a product and a single gcd is taken
    per batch of 128 steps, keeping the inner loop to a few big-int ops.
    Start point and polynomial constant come from a splitmix64 stream
    seeded by n, so runs are deterministic; a failed polynomial (gcd
    collapsing to n even after backtracking) retries with the next seed.
    """
    seed = n
    while True:
        seed = _splitmix64(seed)
        y = seed % n
        seed = _splitmix64(seed)
        c = seed % n
        if c == 0 or c == n - 2:
            c = 1
        g = 1
        r = 1
        q = 1
        x = y
        ys = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r:
                ys = y
                block = r - k
                if block > 128:
                    block = 128
                for _ in range(block):
                    y = (y * y + c) % n
                    q = (q * (x - y)) % n
                g = gcd(q, n)
                if g != 1:
                    break
                k += 128
            r <<= 1
        if g == n:
            # The batch hid the factor; replay it one step at a time.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g


def _sigma_uncached(n):
    counts = {}
    rest = n

    # Factor 2 via lowest-set-bit, factor 3 by direct division (both
    # checks are single ops when the factor is absent).
    if rest & 1 == 0:
        e = (rest & -rest).bit_length() - 1
        counts[2] = e
        rest >>= e
    if rest % 3 == 0:
        e = 0
        while rest % 3 == 0:
            rest //= 3
            e += 1
        counts[3] = e

    # Every remaining prime <= 1000, one gcd per primorial chunk.  The
    # gcd itself tells us exactly which chunk members divide rest.
    for product, members in _CHUNKS:
        if rest == 1:
            break
        g = gcd(rest, product)
        if g == 1:
            continue
        for p in members:
            if g % p == 0:
                e = 0
                while rest % p == 0:
                    rest //= p
                    e += 1
                counts[p] = e
                while g % p == 0:
                    g //= p
                if g == 1:
                    break

    # Cofactor stack: every prime factor here exceeds 1000, so a node
    # <= 10**6 is necessarily prime and skips Miller-Rabin entirely.
    stack = [rest] if rest > 1 else []
    while stack:
        x = stack.pop()
        if x <= 1000000 or _is_prime(x):
            counts[x] = counts.get(x, 0) + 1
            continue
        root = isqrt(x)
        if root * root == x:
            # Prime powers / squares resolve without Rho's sqrt(p) walk.
            stack.append(root)
            stack.append(root)
            continue
        d = _rho(x)
        stack.append(d)
        stack.append(x // d)

    result = 1
    for p, e in counts.items():
        result *= p + 1 if e == 1 else (pow(p, e + 1) - 1) // (p - 1)
    return result


def _sigma(n):
    cached = _CACHE.get(n)
    if cached is None:
        cached = _sigma_uncached(n)
        _CACHE[n] = cached
    return cached


def _solve(data):
    numbers = list(map(int, data.split()))
    if not numbers:
        return b""
    values = numbers[1:1 + numbers[0]]
    if len(values) < numbers[0]:
        values = numbers[1:]
    if not values:
        return b""
    return ("\n".join(map(str, map(_sigma, values))) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    try:
        names = [name for name in sorted(os.listdir(in_dir))
                 if name.endswith(".in")
                 and os.path.isfile(os.path.join(in_dir, name))]
    except OSError:
        names = []
    if not names:
        data = sys.stdin.buffer.read()
        if data.split():
            sys.stdout.buffer.write(_solve(data))
        return
    os.makedirs(out_dir, exist_ok=True)
    for name in names:
        with open(os.path.join(in_dir, name), "rb") as handle:
            payload = _solve(handle.read())
        with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as handle:
            handle.write(payload)


if __name__ == "__main__":
    main()
