"""Factor up to 128 integers below 2^62, fastest exact Python.

Pipeline per number: strip prime factors below 1000 with primorial-gcd
chunks (one gcd per chunk of primes whose product fits in 62 bits,
trial-dividing only inside a chunk that hits), then a deterministic
Miller-Rabin test for 64-bit integers, then Pollard's rho with Brent's
cycle search and batched gcd for the remaining composite part.
"""
import os
from math import gcd, isqrt

PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
    139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211,
    223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283,
    293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379,
    383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461,
    463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563,
    569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643,
    647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739,
    743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829,
    839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937,
    941, 947, 953, 967, 971, 977, 983, 991, 997,
)

# Chunks of primes whose product stays below 2^62: (product, primes).
CHUNKS = []
_prod = 1
_cur = []
for _p in PRIMES:
    if _prod * _p >= 1 << 62:
        CHUNKS.append((_prod, tuple(_cur)))
        _prod = 1
        _cur = []
    _prod *= _p
    _cur.append(_p)
CHUNKS.append((_prod, tuple(_cur)))
del _prod, _cur, _p

# Deterministic Miller-Rabin bases: the seven-base set decides every
# n < 2^64; the five prime bases decide n < 2,152,302,898,747.
BASES_BIG = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
BASES_SMALL = (2, 3, 5, 7, 11)


def is_prime(n):
    """Exact primality for odd n with no prime factor below 1000, n > 1."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in BASES_SMALL if n < 2152302898747 else BASES_BIG:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def rho(n):
    """One nontrivial factor of composite n (no small factors) via
    Pollard-Brent with gcd batched every 128 steps; deterministic
    polynomials x^2 + c for c = 1, 2, ... until one splits n."""
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 128:
                    lim = 128
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        c += 1


def factor_rest(n, out):
    """Append prime factors of n (no prime factor below 1000) to out."""
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    r = isqrt(n)
    if r * r == n:
        factor_rest(r, out)
        factor_rest(r, out)
        return
    d = rho(n)
    factor_rest(d, out)
    factor_rest(n // d, out)


def factor_line(x):
    out = []
    n = x
    for prod, primes in CHUNKS:
        if n == 1:
            break
        p0 = primes[0]
        if p0 * p0 > n:
            break
        if gcd(n, prod) == 1:
            continue
        for p in primes:
            if p * p > n:
                break
            while n % p == 0:
                out.append(p)
                n //= p
            if n == 1:
                break
    if n > 1:
        if n < 1000000:
            out.append(n)  # trial division to 1000 was exhaustive
        else:
            factor_rest(n, out)
    out.sort()
    return ' '.join(map(str, out))


def main():
    name = os.listdir('/input')[0]
    with open('/input/' + name, 'rb') as fh:
        nums = list(map(int, fh.read().split()))
    cache = {}
    lines = []
    for x in nums[1:1 + nums[0]]:
        line = cache.get(x)
        if line is None:
            line = factor_line(x)
            cache[x] = line
        lines.append(line)
    with open('/output/' + name[:-3] + '.out', 'w') as fh:
        fh.write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()
