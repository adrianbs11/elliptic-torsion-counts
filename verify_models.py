"""Exact checks for the parametrizations and local masses in the paper.

Python 3.10+, SymPy 1.12+. No databases, numerical factorization or Sage
are required. Run without -O. Symbols are those in the model tables.
"""
from collections import Counter
from fractions import Fraction
from math import gcd
import sympy as s

a,b,x = s.symbols("a b x")
j = a**2-a*b+b**2
h = a**2-3*a*b+3*b**2
g = a**2-2*a*b+2*b**2
# label: (a1, a2, a3/a2, signed discriminant, reduced degree)
rows = {
 '5': (a-b,-a*b,a, -(a*b)**5*(a*a+11*a*b-b*b),4),
 '6': (a-b,-b*(a+b),a, a**2*b**6*(a+b)**3*(a+9*b),4),
 '7': (a*a+a*b-b*b,a*b*b*(a-b),a*a,
       -(a*b*(a-b))**7*(a**3+5*a*a*b-8*a*b*b+b**3),6),
 '8': (-a*a+4*a*b-2*b*b,-b*b*(a-2*b)*(a-b),a*b,
       a**2*b**8*(a-2*b)**4*(a-b)**8*(a*a-8*a*b+8*b*b),6),
 '9': (a**3+a*b*b-b**3,a*b*b*(a-b)*j,a**3,
       -(a*b*(a-b))**9*j**3*(a**3+3*a*a*b-6*a*b*b+b**3),8),
 '10':(a**3-2*a*a*b-2*a*b*b+2*b**3,-a*b**3*(a-2*b)*(a-b),
       a*(a*a-3*a*b+b*b),
       a**5*b**10*(a-2*b)**5*(a-b)**10*(a*a-3*a*b+b*b)**2*(a*a+2*a*b-4*b*b),8),
 '12':(-a**4+2*a**3*b+2*a*a*b*b-8*a*b**3+6*b**4,b*(a-2*b)*(a-b)**2*h*g,
       -a*(a-b)**3,a*a*b**12*(a-2*b)**6*(a-b)**12*(a*a-6*a*b+6*b*b)*g**3*h**4,10),
 '2x4': (a,-b*(a+4*b),a,a*a*b**4*(a+4*b)**4*(a+8*b)**2,4),
 '2x6': (-19*a*a+2*a*b+b*b,-2*a*(a-b)**2*(5*a-b),b*b-9*a*a,
         64*a**6*(a-b)**6*(3*a-b)**2*(3*a+b)**2*(5*a-b)**6*(9*a-b)**2,6),
 '2x8': (-a**4-8*a**3*b-24*a*a*b*b+64*b**4,
         -4*a*b*b*(a+2*b)*(a+4*b)**2*(a*a+4*a*b+8*b*b),
         -2*b*(a+4*b)*(a*a-8*b*b),
         256*(a*b*(a+2*b)*(a+4*b))**8*(a*a-8*b*b)**2*
         (a*a+4*a*b+8*b*b)**4*(a*a+8*a*b+8*b*b)**2,10)
}


def invariants(l,m,n,e=0):
    u,v,w = l*l+4*m,l*n+2*e,n*n
    c4,c6 = u*u-24*v,-u**3+36*u*v-216*w
    delta = -u*u*(m*n*n-l*n*e-e*e)-8*v**3-27*w*w+9*u*v*w
    return c4,c6,delta


def order_test(l,m,n,order):
    # Generic fibre a=1. Intersect the line joining (0,0) and iP with E.
    l,m,n = [z.subs(a,1) for z in (l,m,n)]
    X,Y = -m, l*m-n
    half = None
    for i in range(2,order-1):
        assert X != 0
        if 2*i == order:
            half = X
            assert s.cancel(2*Y+l*X+n) == 0
        slope = s.cancel(Y/X)
        X = s.factor(s.cancel(slope**2+l*slope-m-X))
        Y = s.factor(s.cancel(-(slope+l)*X-n))
    assert X == 0 and s.cancel(Y+n)==0 and n != 0
    return half


def check_binary():
    for name,(l,m,r,F,L) in rows.items():
        n = m*r
        c4,c6,disc = invariants(l,m,n)
        assert s.expand(disc-F)==0
        assert s.expand(c4**3-c6**2-1728*F)==0
        D = s.Poly(F,a,b).total_degree()
        assert D == 6*(L-2)
        for v,d in [(l,D//12),(m,D//6),(n,D//4),(F,D)]:
            assert all(i+j==d for i,j in s.Poly(v,a,b).monoms())
        P = s.Poly(F,a,b).sqf_part().as_expr()
        assert s.Poly(P,a,b).total_degree()==L
        M = 0
        for z,k in s.factor_list(F,a,b)[1]:
            degree = s.Poly(z,a,b).total_degree()
            assert degree<=3
            M = max(M,k*degree)
        assert 2*M<D or (name=='6' and 2*M==D)
        bad = set()
        for coord,t in [(a,b),(b,a)]:
            J = P.subs(coord,1)
            # Include leading coefficients and both affine charts.
            for val in [s.resultant(c4.subs(coord,1),J,t),s.discriminant(J,t),
                        s.Poly(J,t).LC(),s.Poly(F,a,b).content()]:
                assert val != 0
                bad.update(s.factorint(abs(int(val))))
        assert bad <= {2,3,5,7}
        N = int(name.split('x')[-1])
        deg = sum(gcd(gcd(i,k),N)==1 for i in range(N) for k in range(N))
        assert deg == D*(1 if 'x' in name else 2)
        half = order_test(l,m,n,N)
        if 'x' in name:
            cubic=4*x**3+(l*l+4*m)*x*x+2*l*n*x+n*n
            factors=s.factor_list(cubic,x)[1]
            assert len(factors)==3 and all(z.as_poly(x).degree()==e==1 for z,e in factors)
            roots=[s.factor(-z.subs(x,0)/z.coeff(x,1)) for z,e in factors]
            assert sum(s.cancel(z.subs(a,1)-half)==0 for z in roots)==1
            print('  independent x:', next(z for z in roots if s.cancel(z.subs(a,1)-half)!=0))
        print(name,'D,L,max(rm),bad primes:',D,L,M,sorted(bad))


def check_weighted():
    for l,m,n,e,F in [(0,a,0,b,16*b*b*(a*a-4*b)),
                      (a,0,b,0,b**3*(a**3-27*b)),
                      (a,-b,-a*b,0,a*a*b**4*(a*a+16*b)),
                      (0,-a-b,0,a*b,16*a*a*b*b*(a-b)**2)]:
        c4,c6,disc=invariants(l,m,n,e)
        assert s.expand(disc-F)==s.expand(c4**3-c6**2-1728*F)==0
        assert s.gcd(c4,F).is_number
    print('Special models OK')


def adm2(c,d):
    return (c**3-d*d)%64==0 and (d%4==3 or (c%16==0 and d%32 in (0,8)))


def check_two():
    # Verify the 2-adic residue criterion with a1,a2,a3 fixed and a4,a6 varying.
    pairs=set()
    for l in range(64):
        for m in range(16):
            for n in range(32):
                for e in range(4):
                    c,d,_=invariants(l,m,n,e)
                    pairs.add((c%64,d%32))
    assert pairs=={(i,j) for i in range(64) for j in range(32) if adm2(i,j)}
    print('Admissible (mod 64,mod 32) pairs:',len(pairs))
    vals=Counter()
    for A in range(64):
        for B in range(64):
            if A%4==B%16==0:
                continue
            d=-A*(2*A*A-9*B)
            vals[d%2==0 and adm2(A*A-3*B,d//2)]+=1
    assert vals[True]==72 and sum(vals.values())==4032
    print('C2: scale 2 fraction',Fraction(vals[True],sum(vals.values())))
    for A in range(64):
        for B in range(64):
            if B%4==0:
                continue
            c,d,_=invariants(2*A,-B,-2*A*B)
            assert c%256 != 0
            assert (d%64==0 and adm2(c//16,d//64)) == (A%8==0 and B%4==3)
    print('C4: scale 2 iff 16 | a and b = 3 mod 4')
    for A in range(1,2048,2):
        c,d,_=invariants(A-1,-(A+1),-A*(A+1))
        assert (c%16==d%64==0 and adm2(c//16,d//64)) == (A%8==7)
        if A%8==7:
            assert c%32==16
    print('C6: scale 2 iff 8 | a+b')


if __name__=='__main__':
    assert __debug__
    check_weighted()
    check_binary()
    check_two()
