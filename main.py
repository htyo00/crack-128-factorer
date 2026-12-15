"""Factor up to 128 integers below 2^62, fastest exact Python.

Pipeline per number: strip prime factors below 1000 with one gcd
against their primorial (the gcd is the product of the distinct small
primes dividing the number; factoring that small gcd names them), then
square and cube checks, a deterministic Miller-Rabin test tiered by
size, and Pollard's rho with Brent's cycle search and batched gcd for
the remaining composite part.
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

# Product of the primes below 1000 (1380 bits). One gcd(n, PRIMORIAL)
# in C replaces a gcd per 62-bit chunk: measured 1.2us against 9.7us
# for the 24 chunks on a prime near 2^62.
PRIMORIAL = 1
for _p in PRIMES:
    PRIMORIAL *= _p
del _p

# Deterministic Miller-Rabin bases, tiered by size: (2, 7, 61) decides
# n < 2^32, the five prime bases decide n < 2,152,302,898,747, and the
# seven-base set decides every n < 2^64.
BASES_BIG = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
BASES_MID = (2, 3, 5, 7, 11)
BASES_SMALL = (2, 7, 61)


def is_prime(n):
    """Exact primality for n with no prime factor below 1000, n > 1000.

    Every base is below n in its tier (the largest, 1795265022, only
    runs when n >= 2152302898747) and coprime to n, so no base needs
    reducing modulo n first.
    """
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    if n < 4294967296:
        bases = BASES_SMALL
    elif n < 2152302898747:
        bases = BASES_MID
    else:
        bases = BASES_BIG
    for a in bases:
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
    Pollard-Brent with gcd batched every 64 steps; deterministic
    polynomials x^2 + c for c = 1, 2, ... until one splits n.

    The batch product q is reduced modulo n only every fourth step
    (unrolled), and reset to 1 after each batch whose gcd is 1: the
    differences already checked are coprime to n, so carrying their
    product into the next batch cannot change its gcd. Together these
    measured about 16% faster per inner step than reducing q (with
    abs) at every step. Batch 64 beat 32 and 128 across factor sizes
    2^16 to 2^31 in local timing.
    """
    c = 1
    while True:
        y = 2
        r = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            if r >= 4:
                for _ in range(r >> 2):
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
            else:
                for _ in range(r):
                    y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 64:
                    lim = 64
                q = 1
                for _ in range(lim >> 2):
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                for _ in range(lim & 3):
                    y = (y * y + c) % n
                    q *= x - y
                g = gcd(q, n)
                k += 64
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def factor_rest(n, out):
    """Append prime factors of n (no prime factor below 1000) to out.

    Square and cube checks run before Miller-Rabin: isqrt costs about
    0.13us and a float-seeded cube root about 0.3us, while a square
    would otherwise burn a Miller-Rabin powmod and a prime cube near
    2^60 would send Pollard-Brent through roughly sqrt(p) steps for
    its root p near 2^20. A cube root here exceeds 1000, so cubes
    need n > 10^9. The float seed is corrected to the exact floor
    cube root before use, so no floating-point result is trusted.
    """
    if n == 1:
        return
    r = isqrt(n)
    if r * r == n:
        factor_rest(r, out)
        factor_rest(r, out)
        return
    if n > 1000000000:
        r = round(n ** (1 / 3))
        while (r + 1) * (r + 1) * (r + 1) <= n:
            r += 1
        while r * r * r > n:
            r -= 1
        if r * r * r == n:
            factor_rest(r, out)
            factor_rest(r, out)
            factor_rest(r, out)
            return
    if is_prime(n):
        out.append(n)
        return
    d = rho(n)
    factor_rest(d, out)
    factor_rest(n // d, out)


def factor_line(x):
    out = []
    n = x
    # g is the product of the distinct primes below 1000 dividing n
    # (squarefree, since PRIMORIAL is). Trial-dividing g itself names
    # them, stopping once p*p passes what is left of g; a leftover
    # g > 1 is prime. Each named prime is then divided out of n with
    # its full multiplicity.
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in PRIMES:
            if p * p > g:
                break
            if g % p == 0:
                g //= p
                while n % p == 0:
                    out.append(p)
                    n //= p
                if n == 1:
                    break
        if g > 1 and n > 1:
            while n % g == 0:
                out.append(g)
                n //= g
    if n > 1:
        if n < 1000000:
            out.append(n)  # no prime factor below 1000 remains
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
