"""Rigorous bounds for the opening comparison. Run without -O."""
from fractions import Fraction as Q
from math import prod

if not __debug__:
    raise RuntimeError("Use Python without -O.")

def floorroot(n):
    # The float suggests a seed only. Check the integer inequalities.
    s=round(n**(1/3))
    while s**3>n:
        s-=1
    while (s+1)**3<=n:
        s+=1
    assert s**3<=n<(s+1)**3
    return s

def height():
    n=2**18
    scale=10**12
    def val(u):
        # u/n, integrand cubed = n^4 / max(4*n*|6u-27n|^3,27*(...)^2).
        den=max(4*n*abs(6*u-27*n)**3,27*(u*u-18*u*n+54*n*n)**2)
        return floorroot(scale**3*n**4//den)
    def tail(u):
        # t=u/n, both tails obtained by changing the sign of u
        v=4096*n**6-1152*u**3*n**3+54*u**6
        return floorroot((scale*64)**3*n**12//v**2)
    low=high=0
    for j,k,fn in [(-64,4,val),(4,64,val),(-1,0,tail),(0,1,tail)]:
        a,b=fn(j*n),fn(k*n)
        inner=sum(fn(j*n+(k-j)*i) for i in range(1,n))
        low+=(k-j)*(inner+min(a,b))
        high+=(k-j)*(inner+max(a,b)+n)
    lo,hi=Q(low,n*scale),Q(high,n*scale)
    assert Q('1.5301')<lo<hi<Q('1.5303')
    # Classical Archimedean bounds refined via Machin's identity.
    def atan(x):
        terms=[(-1)**j*x**(2*j+1)/(2*j+1) for j in range(12)]
        return sum(terms),sum(terms[:-1])
    a,b=atan(Q(1,5))
    c,d=atan(Q(1,239))
    p,q=16*a-4*d,16*b-4*c
    r,s=Q('1.7320508'),Q('1.7320509')
    u,v=Q('1.5874010'),Q('1.5874011')
    assert r**2<3<s**2 and u**3<4<v**3
    lower,upper=3*r*u*lo/(4*q),3*s*v*hi/(4*p)
    assert Q('1.004')<lower<upper<Q('1.005')
    print("Integral bounds",float(lo),float(hi))
    print("Height ratio bounds",float(lower),float(upper))

def conductor():
    def factors(p):
        x=Q(1,p)
        n=10**8
        r=floorroot(p*p*n**3)
        def bounds(y):
            z=(1-x)/(1-x*y)
            base=1-x*x
            a=base+2*x*(1-x)*(z-1)+x*x*(1-x)*(1+x*y*y)
            b=base+3*x*(1-x)*(z-1)+x*x*y*(base+3*x*(1-x)*(y*z-1))
            c=(1-x)*(1-x+x*z)+x*(1-x)*y*z+x*(1-x)*sum(
                x**t*((1-x)*y**(1+t)+x*y**(1+2*t)) for t in (1,2))
            return a,b,c
        return bounds(Q(r+1,n))[0],bounds(Q(r,n))[1],bounds(Q(r+1,n))[2]
    a2=factors(2)[0]
    b2=Q(3,32)/(1-Q(floorroot(10**24//2),10**8))
    _,b3,a3=factors(3)
    rest=prod(a/b for a,b,c in map(factors,(5,7,11,13,17,19,23)))
    assert a2<Q('1.75') and b2>Q('.45')
    assert a3<Q('2.84') and b3>Q('2.41') and rest<Q('.42')
    assert Q('1.75')*Q('2.84')*Q('.42')/(2*Q('.45')*Q('2.41'))<1
    print("Conductor ratio upper bound",float(a2*a3*rest/(2*b2*b3)))

def estimates():
    import mpmath as m
    m.mp.dps=42
    fn=lambda u:max(4*abs(6*u-27)**3,27*(u*u-18*u+54)**2)**(-m.mpf(1)/3)
    a,b=[m.findroot(lambda u:4*(6*u-27)**3-27*(u*u-18*u+54)**2,j) for j in (7,53)]
    I=m.quad(fn,[-64,0,4,a,b,64])+sum(
        m.quad(lambda t:64*(4096+k*1152*t**3+54*t**6)**(-m.mpf(2)/3),[0,1])
        for k in (-1,1))
    print("Height ratio estimate",m.nstr(3*m.sqrt(3)*m.root(4,3)*I/(4*m.pi),14))

if __name__=='__main__':
    height()
    conductor()
    estimates()
