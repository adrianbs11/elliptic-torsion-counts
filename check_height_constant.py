"""Check the full rational two-torsion height normalization in Section 9.3 (Remark 9.2).

Python 3.9+ with the standard library. Counts include proper overgroups.
All lattice counts are exact. Only the final normalization uses floating point.
"""
from math import isqrt, pi, sqrt


def check_at_three():
    # In the notation of (5.3.6), the integral pairs form the lattice
    # Lambda = {(a,b): a+b = 0 mod 3}. Check the two coefficient tests.
    integral, excluded = [], []
    for a in range(27):
        for b in range(27):
            A_num = -(a*a-a*b+b*b)
            B_num = -(a+b)*(2*a-b)*(a-2*b)
            passes = A_num % 3 == 0 and B_num % 27 == 0
            assert passes == ((a+b) % 3 == 0)
            if passes:
                integral.append((a,b))
                # r,s are well defined modulo 9 for these residue pairs.
                r, s = (2*a-b)//3, (2*b-a)//3
                if r % 9 == s % 9 == 0:
                    excluded.append((a,b))
    assert len(integral) == 243
    assert excluded == [(0,0),(9,18),(18,9)]
    print("At 3:", len(excluded), "of", len(integral), "integral residue pairs")


def mobius_sieve(limit):
    mu = [1]*(limit+1)
    prime = [True]*(limit+1)
    for p in range(2, limit+1):
        if prime[p]:
            for i in range(p, limit+1, p):
                prime[i] = False
                mu[i] *= -1
            for i in range(p*p, limit+1, p*p):
                mu[i] = 0
    return mu


def raw(D):
    """Count ordered (r,s) with r^2+rs+s^2 <= D and distinct roots."""
    # For fixed r, (2s+r)^2 <= 4D-3r^2. Row sizes agree at r and -r.
    def size(r):
        z = isqrt(4*D-3*r*r)
        return (z-r)//2+(z+r)//2+1
    total = size(0)+2*sum(size(r) for r in range(1,isqrt(4*D//3)+1))
    # The lines r=s, s=-2r, r=-2s intersect only at the origin.
    return total - 1 - 6*isqrt(D//3)


def count(R):
    # n^2 | r,s reduces the quadratic bound by n^4.
    mu = mobius_sieve(isqrt(R))
    pairs = sum(mu[n]*raw(R*R//n**4) for n in range(1,len(mu)) if mu[n])
    assert pairs % 6 == 0
    return pairs//6


if __name__ == '__main__':
    check_at_three()
    for R in (10**4, 10**5, 10**6):
        curves = count(R)
        print(R, curves, f"{curves/(4**(1/3)*R**2):.9f}")
    c = pi/(3*sqrt(3)*4**(1/3)*(pi**4/90))
    print("Limiting coefficient, and 121/120 times it:", c, c*121/120)
