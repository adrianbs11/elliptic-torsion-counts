"""Small-prime quadrature for conductor and minimal discriminant.
The geometry of a polynomial on a ball is tested exactly. Constancy of
Tate data is checked numerically by refining and resampling the grid.
"""
from collections import Counter
from functools import lru_cache
from math import gcd
from fractions import Fraction as Q
from cypari import pari
import mpmath as mp
import sympy as sp
from families import groups, polynomials, a,b

def vp(n,p):
    if not n:return 10**6
    r=0
    while n%p==0:
        n//=p
        r+=1
    return r

@lru_cache(None)
def units(p,i):
    # Representatives of Z_p^*/(Z_p^*)^i via the cyclic unit filtration.
    h=vp(i,p)+(2 if p==2 else 1)
    m=p**h
    U={j for j in range(m) if j%p}
    powers={pow(j,i,m) for j in U}
    result=[]
    while U:
        t=min(U);result.append(t)
        U-={t*u%m for u in powers}
    return result

@lru_cache(None)
def funcs(key):
    _,P=polynomials(key)
    return (sp.lambdify((a,b),groups[key][-1],'math'),
            sp.lambdify((a,b),P,'math'),
            [sp.lambdify((a,b),sp.diff(P,t),'math') for t in (a,b)])

def histogram(key,p,depth,shift=0):
    i,j,_,_,_=groups[key]
    curve,H,deriv=funcs(key)
    counts=Counter()
    # Chart 0 has v(a)<i. Chart 1 has v(a)>=i, v(b)<j.
    for fixed,k in enumerate((i,j)):
        start=i if fixed else 0
        assert depth>=start
        for v in range(k):
            reps=units(p,k)
            for u in reps:
                c=u*p**v
                def pair(t):
                    return (t,c) if fixed else (c,t)
                def data(t):
                    red=pari.elllocalred(pari.ellinit(curve(*pair(t))),p)
                    return int(red[0]),vp(int(red[2][0]),p)
                def ball(r,h,M):
                    # Taylor expansion on r + M Z_p, M=p^h.
                    x=vp(H(*pair(r)),p)
                    z=vp(deriv[1-fixed](*pair(r)),p)
                    if x<min(h+z,2*h):
                        geom=False;level=x
                    elif z<h and x>=h+z:
                        geom=True;level=h+z
                    else:
                        assert h<60
                        for n in range(p):ball(r+M*n,h+1,M*p)
                        return
                    # For a geometric ball, test shells at levels 0,1,2,4,8.
                    if geom:
                        root=r
                        vals=set()
                        for l in range(9):
                            candidates=[root+M*p**l*n for n in range(p)]
                            if l in [0,1,2,4,8]:
                                for y in candidates:
                                    if vp(H(*pair(y)),p)==level+l:
                                        vals.add(data(y))
                            root=next(y for y in candidates if vp(H(*pair(y)),p)>level+l)
                        if len(vals)>1:
                            assert h<60
                            for n in range(p):ball(r+M*n,h+1,M*p)
                            return
                        f,scale=vals.pop()
                    else:
                        f,scale=data(r+M*shift)
                    counts[(level-f,geom,scale)]+=Q(p-1,p**(1+v+h)*len(reps))
                for r in range(0,p**depth,p**start):ball(r,depth,p**depth)
    assert sum(counts.values())==1-Q(1,p**(i+j))
    return counts

def evaluate(key,p,counts):
    d=mp.mpf(str(groups[key][2])) if key!='1' else mp.mpf(6)/5
    alpha=6/(6+d)
    tail=(1-mp.mpf(1)/p)/(1-p**(alpha-1))
    C=D=mp.mpf(0)
    for (q,g,u),mass in counts.items():
        volume=mp.mpf(mass.numerator)/mass.denominator
        C+=volume*p**(alpha*q)*(tail if g else 1)
        D+=volume*p**(12*u/d)
    return D,C

depths={2:11,3:6,5:4,7:4,11:3,13:3}
def small(key,p,extra=0):
    return evaluate(key,p,histogram(key,p,depths[p]+extra,1+extra))

if __name__=='__main__':
    import sys
    mp.mp.dps=35
    extra=int(sys.argv[1]) if len(sys.argv)>1 else 0
    for key in groups:
        for p in (2,3,5,7):
            D,C=small(key,p,extra)
            print(key,p,mp.nstr(D,24),mp.nstr(C,24),flush=True)
