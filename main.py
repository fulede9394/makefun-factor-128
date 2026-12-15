"""Factor up to 128 integers below 2^62, fast.

Pipeline per number: strip small factors with primorial-chunk gcds,
test primality with deterministic Miller-Rabin bases for < 2^64,
split what remains with Brent's Pollard rho (batched gcd).
Perfect squares are peeled with isqrt so prime squares never reach rho.
"""

import os
from math import gcd, isqrt

# Primes up to 1000, sieved once at import (168 primes).
def _sieve(limit=1000):
    flags = bytearray(b"\x01") * (limit + 1)
    flags[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if flags[i]:
            flags[i * i :: i] = b"\x00" * len(flags[i * i :: i])
    return [i for i, f in enumerate(flags) if f]

SMALL = _sieve()

# Primorial chunks: product of consecutive small primes kept under 2^62,
# so one gcd tells whether any prime in the chunk divides n.
CHUNKS = []
_prod, _group = 1, []
for _p in SMALL:
    if _prod * _p >= 1 << 62:
        CHUNKS.append((_prod, _group))
        _prod, _group = 1, []
    _prod *= _p
    _group.append(_p)
if _group:
    CHUNKS.append((_prod, _group))

# Deterministic Miller-Rabin bases for n < 2^64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def rho(n):
    """Brent's Pollard rho; returns a nontrivial factor of composite n."""
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y, r, q, g = 2, 1, 1, 1
        m = 128
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1  # unlucky polynomial; retry with the next constant


def factor(n, out):
    # Strip small factors chunk by chunk. The p*p guard inside the
    # loop matters once n shrinks: past it, n is 1 or prime, and the
    # chunk gcds below would only re-prove that at full price.
    for prod, group in CHUNKS:
        if n == 1:
            return
        if gcd(n, prod) == 1:
            continue
        for p in group:
            if p * p > n:
                break
            while n % p == 0:
                out.append(p)
                n //= p
            if n == 1:
                return
    _split(n, out)


def _split(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    r = isqrt(n)
    if r * r == n:
        _split(r, out)
        _split(r, out)
        return
    d = rho(n)
    _split(d, out)
    _split(n // d, out)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = next(f for f in os.listdir(in_dir) if f.endswith(".in"))
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    count, values = nums[0], nums[1 : 1 + nums[0]]
    lines = []
    for v in values:
        facs = []
        factor(v, facs)
        facs.sort()
        lines.append(" ".join(map(str, facs)))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
