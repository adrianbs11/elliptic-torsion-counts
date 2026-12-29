"""Exact signed counts for curves with a rational point of order three.

Run with Python 3.10 or later. Only standard-library modules are needed.
The arithmetic counts include larger torsion groups. The limit for the
signed difference is unchanged when one requires exact C3.
Default bounds 10^6, 10^9, ..., 10^18. Pass integers to change them.
Time O(X^(1/3)), ignoring bit complexity. Memory O(1) apart from big integers.
"""
from math import pi, sqrt
import sys


def floor_cuberoot(n):
    """Floor of the real cube root, including negative integers."""
    if n < 0:
        return -1 - floor_cuberoot(-n - 1)
    if n < 8:
        return int(n > 0)
    r = 1 << ((n.bit_length() + 2) // 3)
    while True:
        v = (2 * r + n // (r * r)) // 3
        if v >= r:
            return r
        r = v


def mobius(n):
    sign = 1
    p = 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            sign = -sign
        p += 1
    return -sign if n > 1 else sign


def all_pairs(x):
    pos = neg = 0
    for b in range(1, floor_cuberoot(x) + 1):
        y = 27 * b
        width = x // (b ** 3)
        pos += floor_cuberoot(y + width) - floor_cuberoot(y)
        neg += floor_cuberoot(y - 1) - floor_cuberoot(y - width - 1)
    return pos, neg


def primitive_counts(x):
    pos = neg = 0
    d = 1
    while d ** 12 <= x:
        mu = mobius(d)
        if mu:
            p, m = all_pairs(x // (d ** 12))
            pos += mu * p
            neg += mu * m
        d += 1
    return pos, neg


def check():
    for n in range(-2000, 2001):
        r = floor_cuberoot(n)
        assert r ** 3 <= n < (r + 1) ** 3
    for x in (1, 27, 1000, 4096, 12345, 10**5):
        brute = [0, 0]
        for b in range(1, floor_cuberoot(x) + 1):
            for a in range(-100, 101):
                disc = b ** 3 * (a ** 3 - 27 * b)
                if 0 < abs(disc) <= x and not any(
                    a % d == 0 and b % (d ** 3) == 0
                    for d in range(2, floor_cuberoot(b) + 1)
                ):
                    brute[int(disc < 0)] += 1
        assert tuple(brute) == primitive_counts(x)


if __name__ == "__main__":
    check()
    print("X,positive,negative,normalized_difference,limit")
    bounds = [int(v) for v in sys.argv[1:]] or [10 ** k for k in range(6, 19, 3)]
    for x in bounds:
        if x <= 0:
            raise ValueError("Bounds must be positive integers")
        pos, neg = primitive_counts(x)
        diff = (neg - pos) / (x ** (1 / 3))
        limit = pi * sqrt(3) / (4 * (pi ** 4 / 90))
        print(f"{x},{pos},{neg},{diff:.9f},{limit:.9f}")
