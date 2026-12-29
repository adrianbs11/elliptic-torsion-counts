"""Signed real areas using four compact charts and graded Gauss quadrature."""
from functools import lru_cache
import mpmath as mp
import sympy as sp
from families import a,b,groups,polynomials
from products import exponent
from fractions import Fraction as Q
@lru_cache(None)
def rule(nodes,dps):
    x,w=mp.gauss_quadrature(nodes,'legendre')
    return [(((1+t)/2)**12,6*v*((1+t)/2)**11) for t,v in zip(x,w)]

def areas(key,conductor,nodes):
    i,j,d,m,_=groups[key]
    F,P=polynomials(key)
    k=mp.mpf(j)/i
    exponent0=exponent(key) if conductor else 1/Q(d)
    beta=mp.mpf(exponent0.numerator)/exponent0.denominator
    V=[mp.mpf(0),mp.mpf(0)]
    for fix,free,jac in ((a,b,1),(b,a,k)):
        for sign in (-1,1):
            poly=sp.Poly(P.subs(fix,sign),free)
            roots=[mp.mpf(-1),mp.mpf(1)]
            for r in poly.real_roots():
                if -1<r<1:roots.append(mp.mpf(str(r.evalf(mp.mp.dps))))
            roots=sorted(set(roots))
            f=sp.lambdify(free,F.subs(fix,sign),'math')
            h=sp.lambdify(free,P.subs(fix,sign),'math') if conductor else f
            for left,right in zip(roots,roots[1:]):
                mid=(left+right)/2
                ix=int(f(mid)<0)
                for z in (left,right):
                    u=mid-z
                    val=mp.fsum(w*abs(h(z+u*t))**(-beta) for t,w in rule(nodes,mp.mp.dps))
                    V[ix]+=jac*abs(u)*val/(1+k)
    return V

if __name__=='__main__':
    mp.mp.dps=74
    for key in groups:
        for N in (80,160):
            V=areas(key,True,N)
            W=areas(key,False,N) if key not in ('1','2','3','4','6') else []
            print(key,N,*(mp.nstr(x,23) for x in V+W),flush=True)
