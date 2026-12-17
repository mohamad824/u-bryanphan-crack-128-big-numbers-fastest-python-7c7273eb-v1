"""Fastest-Python factorer: prime factors of up to 128 integers below 2^62.

Pipeline per number:
  1. One gcd against the primorial of the primes below 1000 strips every
     small factor at once (the gcd itself names which primes to divide out).
  2. Perfect-square and perfect-cube checks catch prime powers directly.
  3. A deterministic Miller-Rabin test (base sets proven for the size of
     the candidate, the 7-base set proven below 2^64 for the largest)
     decides primality, so strong pseudoprimes cannot slip through.
  4. Pollard's rho with Brent cycle search and batched gcd splits any
     remaining composite; seeds are fixed, so runs are deterministic.
"""
import os
from math import gcd, isqrt

_PRIMES = (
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

_PRIMORIAL = 1
for _p in _PRIMES:
    _PRIMORIAL *= _p


def _is_prime(n):
    # Deterministic Miller-Rabin; the base set shrinks with n using the
    # proven thresholds for the first prime bases, and the largest range
    # uses the seven bases proven to decide every integer below 2^64.
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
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


def _rho(n):
    # Pollard-Brent: walk y -> y^2 + c, accumulating the product of the
    # differences from the block anchor and taking one gcd per batch.
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        ys = y
        x = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r:
                ys = y
                lim = r - k
                if lim > 64:
                    lim = 64
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                if g > 1:
                    break
                k += 64
            r <<= 1
        if g < n:
            return g
        # The batch swallowed both factors; replay it step by step.
        g = 1
        while g == 1:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
        if g < n:
            return g
        c += 1


def _split(n, out):
    # n > 1 and coprime to every prime below 1000.
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if m < 1018081:
            # Coprime to every prime below 1000, so a composite here would
            # need two factors of at least 1009 -- impossible below 1009^2.
            out.append(m)
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        if m > 1000000000:
            t = round(m ** (1.0 / 3.0))
            while (t + 1) ** 3 <= m:
                t += 1
            while t ** 3 > m:
                t -= 1
            if t * t * t == m:
                stack.append(t)
                stack.append(t)
                stack.append(t)
                continue
        if _is_prime(m):
            out.append(m)
            continue
        d = _rho(m)
        stack.append(d)
        stack.append(m // d)


def _factor(n):
    out = []
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        gg = g
        for p in _PRIMES:
            if p * p > gg:
                if gg > 1:
                    while n % gg == 0:
                        n //= gg
                        out.append(gg)
                break
            if gg % p == 0:
                while n % p == 0:
                    n //= p
                    out.append(p)
                while gg % p == 0:
                    gg //= p
                if gg == 1:
                    break
    if n > 1:
        _split(n, out)
    out.sort()
    return out


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = [f for f in os.listdir(in_dir) if f.endswith(".in")][0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    cache = {}
    lines = []
    for x in nums[1:1 + nums[0]]:
        hit = cache.get(x)
        if hit is None:
            hit = " ".join(map(str, _factor(x)))
            cache[x] = hit
        lines.append(hit)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
