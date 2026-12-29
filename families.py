"""Integral equations and the two polynomials used in the counts."""
import sympy as sp
from verify_models import a,b,rows
# key: primitivity weights i,j, d, marking multiplicity, (a1,a2,a3,a4,a6)
groups = {
 '1':(4,6,sp.Rational(6,5),1,(0,0,0,a,b)),
 '2':(2,4,2,1,(0,a,0,b,0)),
 '3':(1,3,3,2,(a,0,b,0,0)),
 '2x2':(2,2,3,6,(0,-a-b,0,a*b,0)),
 '4':(1,2,4,2,(a,-b,-a*b,0,0))}
for key,(l,m,r,F,L) in rows.items():
    groups[key]=(1,1,sp.Poly(F,a,b).total_degree()//2,
                 {'5':4,'6':2,'7':6,'8':4,'9':6,'10':4,'12':4,
                  '2x4':8,'2x6':12,'2x8':16}[key],(l,m,m*r,0,0))
def polynomials(key):
    if key=='1':
        # Both signs combined, short equation. Incorporate 16 in the real area.
        H=16*(4*a**3+27*b**2)
        return -H,H
    F={'2':16*b**2*(a**2-4*b),'3':b**3*(a**3-27*b),
       '4':a**2*b**4*(a**2+16*b),'2x2':16*(a*b*(a-b))**2}
    f=F[key] if key in F else rows[key][3]
    P=sp.Poly(f,a,b).sqf_part().as_expr()
    assert sp.Poly(P,a,b).content()==1
    return f,sp.factor(P)
