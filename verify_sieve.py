"""Exact rational exponent and finite divisor-sum tests. Standard Python only."""
from fractions import Fraction as Q
from itertools import product
from math import gcd


def check_exponents():
    # label, k, D0, L, d, largest deg(f)*mult(f) or zero for a harmonic row
    rows = [('2',2,6,4,2,0),('3',3,12,6,3,0),('4',2,12,5,4,0),
            ('2x2',1,6,3,3,2),('5',1,12,4,6,5),('6',1,12,4,6,0),
            ('7',1,24,6,12,7),('8',1,24,6,12,8),('9',1,36,8,18,9),
            ('10',1,36,8,18,10),('12',1,48,10,24,12),
            ('2x4',1,12,4,6,4),('2x6',1,24,6,12,6),('2x8',1,48,10,24,8)]
    delta = Q(1,200)
    for name,k,D,L,d,j in rows:
        w = 1+k
        alpha = Q(w,L)
        s = (1+alpha)/2
        assert w*d == D and 6*(L-w)==D and alpha==Q(6,6+d)
        if j:
            assert Q(j,D)<=Q(5,12)
            discr = Q(2,7*D)
        else:
            discr = Q(1,4*D)
        assert discr > Q(1,200)
        # All entries are powers of T saved relative to T^w.
        big = [Q(1,20)-w*delta,w-(w-Q(1,2))*(1+delta),
               s/20-w*delta,1-(w-1)*delta-Q(1,2), w-Q(9,10)]
        assert min(big)>=Q(1,100)
        savings=[min(big)-Q(1,1000),delta*(L-w)-Q(L,10000),
                 delta*(L-w)/2,(s-alpha)/10,
                 1-(w-1)*delta-Q(1,2),w-Q(9,10)]
        if alpha>Q(1,2):
            savings.append(L*(alpha-Q(1,2)-Q(1,10000)))
        assert min(savings)/L>Q(1,2000)
        print(name, 'discriminant saving',discr,'conductor saving at least',min(savings)/L)


def divisors(n):
    return [i for i in range(1,n+1) if n%i==0]


def mu(n):
    d=2
    val=1
    while d*d<=n:
        if n%d==0:
            val=-val
            n//=d
            if n%d==0:
                return 0
        d+=1
    return val if n==1 else -val


def check_divisors():
    # bad is the product of primes witnessing failed primitivity outside S.
    # Their exponents in q are one. For q <= M increasing M changes nothing.
    count=0
    for q in range(1,301):
        ds=divisors(q)
        for bad in ds:
            if not mu(bad) or gcd(bad,q//bad)>1:
                continue
            for n in ds:
                weight=sum(mu(l) for l in ds if q%(n*l)==0 and gcd(n,bad)==1)
                assert weight==int(n==q and bad==1)
                count+=1
    print(count,'individual divisor coefficients checked')


def check_simultaneous():
    # Costs here are powers p^(-r-t); the cancellation branches are
    # subdivided by the additional valuation z beyond the tied valuations.
    count=0
    for r,t,z in product(range(1,15),range(1,15),range(10)):
        for name,k,i,j in [('2',2,2,4),('3',3,1,3),('4',2,1,2),('2x2',1,2,2)]:
            if r>=i and t>=j:
                continue
            if z and r*k!=t:
                continue
            e=t+min(r*k,t)+z-2+(r if name in ('4','2x2') else 0)
            assert e>=0 and r+t+z>=e+1
            count+=1
    print(count,'simultaneous valuation branches checked')


if __name__=='__main__':
    assert __debug__
    check_exponents()
    check_divisors()
    check_simultaneous()
