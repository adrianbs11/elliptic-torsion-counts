"""Exact counts for the numerical illustration in the introduction, the remark
on the two height constants, and the section on the rate of convergence.

1. Curves whose torsion contains C3, respectively C2 x C2, with H(E) <= X
   (exact integer counts, primitivity by Moebius inversion).
2. Curves whose torsion contains C3 (by sign), C2 x C2, respectively C5
   (by sign), with |Delta_E| <= X (exact counts of primitive parameter pairs).
   The counts for C3 use Three_torsion_check.py.

Run:  python convergence.py          (several minutes)
"""
import math
from math import isqrt
import numpy as np

ZETA4 = 1.0823232337111382
from Three_torsion_check import primitive_counts as c3_counts

I_HEIGHT = 1.53020726738          # the integral I in the proof of the proposition on the reversal
A3 = 1 / (4 * ZETA4)              # A^+ = A^- for C3, equal to 1/(4 zeta(4))
B3P, B3M = -0.57328490, 0.68359426  # B^+ and B^- for C3
B22 = 1.70038299                  # B^+ for C2 x C2
B5P, B5M = 1.27863676, 2.21466382  # B^+ and B^- for C5


def icbrt(n):
    x = int(round(n ** (1 / 3)))
    while x * x * x > n:
        x -= 1
    while (x + 1) ** 3 <= n:
        x += 1
    return x


def ceil_sqrt(n):
    r = isqrt(n)
    return r if r * r == n else r + 1


def mobius_upto(n):
    mu = [1] * (n + 1)
    isp = [True] * (n + 1)
    for p in range(2, n + 1):
        if isp[p]:
            for k in range(p, n + 1, p):
                if k > p:
                    isp[k] = False
                mu[k] *= -1
            for k in range(p * p, n + 1, p * p):
                mu[k] = 0
    return mu


# ---------------------------------------------------------------- height
def nall_c3(Y):
    """Pairs (t,y), not both zero and nonsingular, with
    A = 6ty - 27t^4, B = y^2 - 18t^3 y + 54t^6, max(4|A|^3, 27B^2) <= Y."""
    if Y < 27:
        return 0
    c1 = icbrt(Y // 4)
    c2 = isqrt(Y // 27)
    tot = 0
    t = 1
    while True:
        t3 = t ** 3
        t4 = t3 * t
        t6 = t3 * t3
        lo1 = -((-(27 * t4 - c1)) // (6 * t))
        hi1 = (27 * t4 + c1) // (6 * t)
        cnt = 0
        if lo1 <= hi1:
            zmax = isqrt(27 * t6 + c2)
            inner = 27 * t6 - c2
            if inner > 0:
                zmin = ceil_sqrt(inner)
                sets = [(9 * t3 - zmax, 9 * t3 - zmin), (9 * t3 + zmin, 9 * t3 + zmax)] if zmin <= zmax else []
            else:
                sets = [(9 * t3 - zmax, 9 * t3 + zmax)]
            for lo, hi in sets:
                lo, hi = max(lo, lo1), min(hi, hi1)
                if lo <= hi:
                    cnt += hi - lo + 1
                    for sing in (0, 4 * t3):      # discriminant 27 t^12 u^3 (u-4), u = y/t^3
                        if lo <= sing <= hi:
                            cnt -= 1
        tot += cnt
        if cnt == 0 and 108 * t ** 12 > Y:
            break
        t += 1
    y0 = isqrt(isqrt(Y // 27))                    # t = 0: A = 0, B = y^2
    return 2 * tot + 2 * y0


def height_c3(X):
    nmax = int(round(X ** (1 / 12))) + 2
    mu = mobius_upto(nmax)
    s = 0
    for n in range(1, nmax + 1):
        if mu[n] and X // n ** 12 >= 27:
            s += mu[n] * nall_c3(X // n ** 12)
    return s // 2                                  # (t,y) and (-t,-y) give one curve


def nall_22(rho):
    """Pairs (r,s) with r^2+rs+s^2 <= rho and r, s, -r-s distinct."""
    if rho < 1:
        return 0
    rmax = isqrt(4 * rho // 3)
    tot = 0
    step = 5_000_000
    for start in range(-rmax, rmax + 1, step):
        r = np.arange(start, min(start + step, rmax + 1), dtype=np.int64)
        disc = 4 * rho - 3 * r * r
        ok = disc >= 0
        r, disc = r[ok], disc[ok]
        q = np.floor(np.sqrt(disc.astype(np.float64))).astype(np.int64)
        q = np.where(q * q > disc, q - 1, q)
        q = np.where((q + 1) * (q + 1) <= disc, q + 1, q)
        cnt = (q - r) // 2 + (r + q) // 2 + 1
        tot += int(cnt[cnt > 0].sum())
    m = isqrt(rho // 3)
    return tot - (3 * (2 * m + 1) - 2)             # remove r=s, s=-2r, r=-2s


def height_22(X):
    rho = icbrt(X // 4)
    nmax = isqrt(isqrt(rho)) + 2
    mu = mobius_upto(nmax)
    s = 0
    for n in range(1, nmax + 1):
        if mu[n] and rho // n ** 4 >= 1:
            s += mu[n] * nall_22(rho // n ** 4)
    return s // 6                                  # six orderings of the roots


# ---------------------------------------------------------- discriminant
def squarefree_table(n):
    s = np.ones(n + 1, dtype=bool)
    for p in range(2, isqrt(n) + 1):
        s[p * p::p * p] = False
    return s


def disc_22(X):
    """Curves containing C2 x C2 with Delta_E <= X: primitive pairs / 6.
    The model y^2 = x(x-a)(x-b) has discriminant 16 a^2 b^2 (a-b)^2 and is
    minimal except on {16|a, b=3 mod 4} and its two images, where the scale
    at 2 is two. Pairs are primitive when gcd(a,b) is squarefree."""
    lim0, lim1 = isqrt(X // 16), isqrt((X * 4096) // 16)     # |ab(a-b)| <= lim_u
    bmax = isqrt(lim1) + 2
    sqf = squarefree_table(bmax + 2)
    pairs = 0
    for b in range(-bmax, bmax + 1):
        if b == 0:
            continue
        c = lim1 // abs(b)                                   # |a(a-b)| <= c
        r = isqrt(b * b + 4 * c) + 2
        inner = b * b - 4 * c
        if inner > 16:
            # a(a-b) >= -c fails strictly between the two roots of a^2-ab+c
            q = isqrt(inner) - 2
            lo1, hi1 = (b - r) // 2 - 1, (b - q) // 2 + 1
            lo2, hi2 = (b + q) // 2 - 1, (b + r) // 2 + 1
            if hi1 >= lo2:
                arr = np.arange(lo1, hi2 + 1, dtype=np.int64)
            else:
                arr = np.concatenate((np.arange(lo1, hi1 + 1, dtype=np.int64),
                                      np.arange(lo2, hi2 + 1, dtype=np.int64)))
        else:
            arr = np.arange((b - r) // 2 - 1, (b + r) // 2 + 2, dtype=np.int64)
        P = np.abs(arr * (arr - b)) * abs(b)
        u = ((arr % 16 == 0) & (b % 4 == 3)) | ((b % 16 == 0) & (arr % 4 == 3)) | (((arr - b) % 16 == 0) & (arr % 4 == 1))
        keep = (P > 0) & (P <= np.where(u, lim1, lim0))
        g = np.gcd(arr[keep], abs(b))
        pairs += int(sqf[g].sum())
    assert pairs % 6 == 0
    return pairs // 6


def f5(a, b):
    return -(a * b) ** 5 * (a * a + 11 * a * b - b * b)


def disc_5(X):
    """Curves containing C5 with |Delta_E| <= X, by sign: coprime pairs / 4.
    (The model is minimal at every prime.)"""
    R = int(X ** (1 / 7)) + 10
    xs = np.arange(-R, R + 1, dtype=np.float64)
    cnt = {1: 0, -1: 0}
    for y in range(-R, R + 1):
        if y == 0:
            continue
        v = -(xs * y) ** 5 * (xs * xs + 11 * xs * y - y * y)
        m = (np.abs(v) <= X * (1 + 1e-9)) & (v != 0)
        xa = xs[m].astype(np.int64)
        xa = xa[np.gcd(xa, abs(y)) == 1]
        for x in xa.tolist():
            F = f5(x, y)
            if F != 0 and abs(F) <= X:
                cnt[1 if F > 0 else -1] += 1
    assert cnt[1] % 4 == 0 and cnt[-1] % 4 == 0
    return cnt[1] // 4, cnt[-1] // 4


if __name__ == "__main__":
    c3 = I_HEIGHT / (4 * ZETA4)
    c22 = math.pi / (3 * math.sqrt(3) * 4 ** (1 / 3) * ZETA4)
    print("Height (remark on the two height constants).")
    print("  Constants: I/(4 zeta(4)) = %.7f,  pi/(3 sqrt3 4^(1/3) zeta(4)) = %.7f,  121/120 times the latter = %.7f" % (c3, c22, c22 * 121 / 120))
    for e in (24, 36, 48):
        X = 10 ** e
        n3, n22 = height_c3(X), height_22(X)
        x3 = X ** (1 / 3)
        print("  X=1e%d: containing C3: %d (%.7f X^(1/3));  containing C2xC2: %d (%.7f X^(1/3));  ratio %.6f" % (e, n3, n3 / x3, n22, n22 / x3, n3 / n22))

    print("Discriminant, C3, by sign (main term X^(1/3) (A log X + B) with A = 1/(4 zeta(4)) = %.8f, B+ = %.8f, B- = %.8f):" % (A3, B3P, B3M))
    c3counts = {}
    for e in (12, 15, 18, 21):
        X = 10 ** e
        p, m = c3_counts(X)
        c3counts[e] = (p, m)
        x3, lg = X ** (1 / 3), math.log(X)
        print("  X=1e%d: Delta>0: %d (main term %.0f);  Delta<0: %d (main term %.0f)" % (e, p, x3 * (A3 * lg + B3P), m, x3 * (A3 * lg + B3M)))

    print("Discriminant, C2 x C2 (main term %.8f X^(1/3)):" % B22)
    c22counts = {}
    for e in (9, 12, 15, 18):
        X = 10 ** e
        n = disc_22(X)
        c22counts[e] = n
        print("  X=1e%d: %d curves (main term %.0f)" % (e, n, B22 * X ** (1 / 3)))

    print("Discriminant, C5 (main terms %.8f and %.8f times X^(1/6)):" % (B5P, B5M))
    for e in (12, 18, 24):
        X = 10 ** e
        p, m = disc_5(X)
        print("  X=1e%d: Delta>0: %d (main term %.0f);  Delta<0: %d (main term %.0f)" % (e, p, B5P * X ** (1 / 6), m, B5M * X ** (1 / 6)))

    print("Numerical illustration in the introduction (both signs together):")
    for e in (12, 15, 18):
        X = 10 ** e
        x3, lg = X ** (1 / 3), math.log(X)
        n3 = sum(c3counts[e])
        m3 = x3 * (2 * A3 * lg + B3P + B3M)
        n22, m22 = c22counts[e], B22 * x3
        print("  X=1e%d: C3: %d, main term %.0f, error %+.4f%%;  C2xC2: %d, main term %.0f, error %+.1f%%;  ratio of the counts %.2f" % (
            e, n3, m3, 100 * (n3 / m3 - 1), n22, m22, 100 * (n22 / m22 - 1), n3 / n22))

    X = 5 * 10 ** 5
    print("Conductor main terms at X = 5e5: C3: %.0f;  C2xC2: %.0f;  C2: %.0f;  all curves: %.0f" % (
        (5.12062645 + 10.24125289) * X ** (2 / 3), 95.03697480 * X ** (2 / 3),
        (212.00194635 + 87.81408143) * X ** 0.75, 91.04838404 * X ** (5 / 6)))
    print("  crossover C_{C2} X^(3/4) = c_N X^(5/6) at X = %.3g" % (((212.00194635 + 87.81408143) / 91.04838404) ** 12))
