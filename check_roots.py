"""Check the simple root counts and a third Euler tail cutoff."""
import csv
import sympy as sp
import mpmath as mp
from families import a,b,polynomials,groups
from products import roots, product

mp.mp.dps=52
with open("results/fine_factors.csv") as data:
    recorded={r["G"]:mp.mpf(r["C_above7"]) for r in csv.DictReader(data)}
for g,(i,j,*_) in groups.items():
    _,P=polynomials(g)
    h=sp.lambdify((a,b),P,"math")
    for p in sp.primerange(11,258):
        if i==j:
            n=sum(h(t,1)%p==0 for t in range(p))+(h(1,0)%p==0)
        else:
            # Count affine zeros off the origin. Each branch contributes p-1.
            n,r=divmod(sum(h(s,t)%p==0 for s in range(p) for t in range(p))-1,p-1)
            assert r==0
        assert n==roots(g,p),(g,p,n)
    v=product(g,401,11)
    assert abs(v-recorded[g])<mp.mpf("1e-15"),(g,v,recorded[g])
    print(g,"passed",mp.nstr(v,20),flush=True)
