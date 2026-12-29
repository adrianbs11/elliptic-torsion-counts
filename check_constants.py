"""Numerical second-coefficient check via the t = a/|b|^(1/k) integral.
Run with mpmath. Values are numerical diagnostics, not intervals.
"""
import mpmath as m
from collections import Counter
from verify_models import adm2
m.mp.dps=40
Z=m.zeta
def coeff(group,sgn,delta):
    # delta = sign of b, sgn = desired sign of Delta
    k,d,c,h,u,M,step={2:(2,2,16,64,6,1,2),3:(3,3,1,8,4,2,1),
                       4:(2,4,1,16,3,2,1),6:(1,6,1,8,2,2,1)}[group]
    w=1+k
    D=w*d
    if group==3: sgn*=delta
    exp=-m.mpf(1)/d
    forms={2:[(2,1,-4*delta)],3:[(3,1,-27*delta)],
           4:[(1,2,0),(2,1,16*delta)],6:[(1,2,0),(1,3,delta),(1,1,9*delta)]}
    def val(x):
        return c*m.fprod((x**r+b)**e for r,e,b in forms[group])
    def fun(x):
        y=sgn*val(x)
        return y**exp if y>0 else m.mpf(0)
    roots={2:([-2,2] if delta>0 else []),3:[3*delta],
           4:([-4,0,4] if delta<0 else [0]),6:[-9*delta,-delta,0]}[group]
    R=16
    L=m.mpf(0)
    J=m.quad(fun,[-R]+sorted(roots)+[R])
    for pm in [-1,1]:
        if sgn*val(pm*R)<0:
            continue
        lam=c**exp
        L+=lam
        def tail(y):
            if y==0: return 0
            scaled=c*m.fprod((pm**r+b*y**r)**e for r,e,b in forms[group])
            return (abs(scaled)**exp-lam)/y
        J+=m.quad(tail,[0,m.mpf(1)/R])-lam*(m.log(R)+1-m.log(lam))
    I=k*J/w
    counts=Counter()
    for a in range(h):
        for j in range(1,h+1):
            b=delta*j
            if group==2:
                if a%4==b%16==0: continue
                y=-a*(2*a*a-9*b)
                scale=y%2==0 and adm2(a*a-3*b,y//2)
            elif group==3:
                if a%2==0 and b%8==0: continue
                scale=False
            elif group==4:
                if a%2==b%4==0: continue
                scale=a%16==0 and b%4==3
            else:
                if a%2==b%2==0: continue
                scale=(a+b)%8==0
            counts[j,int(scale)]+=1
    z=lambda t:(1-2**(-t))*Z(t)
    C=1/z(m.mpf(u))
    Cp=-m.diff(z,m.mpf(u))/z(m.mpf(u))**2
    A=B=m.mpf(0)
    for (j,e),n in counts.items():
        v=n*m.power(2,12*e/m.mpf(d))/(M*h*h)
        A+=v*C*L*k/D
        B+=v*(C*(I+L*(-m.digamma(m.mpf(j)/h)-m.log(h)+12*e*k*m.log(2)/D))
              +Cp*L*k*step)
    return A,B
if __name__=='__main__':
    for group in [2,3,4,6]:
        for sgn in [1,-1]:
            rs=[coeff(group,sgn,delta) for delta in [-1,1]]
            print(group,sgn,*[m.nstr(sum(v),13) for v in zip(*rs)])
