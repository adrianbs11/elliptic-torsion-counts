"""Recompute the table in the paper. Run without -O."""
from pathlib import Path
import argparse, csv
import mpmath as mp
from families import groups
from areas import areas
from local import small
from products import product
from check_constants import coeff

S=(2,3,5,7)
order=['1','2','3','2x2','4','5','6','2x4','7','8','2x6','9','10','12','2x8']
def fmt(x): return mp.nstr(x,18) if x is not None else ''
def run(fine=False):
    directory=Path('results')
    directory.mkdir(exist_ok=True)
    tag='fine' if fine else 'base'
    n,B,K=(160,257,10) if fine else (80,101,8)
    with (directory/(tag+'.csv')).open('w',newline='') as c,(directory/(tag+'_factors.csv')).open('w',newline='') as f:
        table,logs=csv.writer(c),csv.writer(f)
        table.writerow(['G','A+','A-','B+','B-','C+','C-','c_Delta','c_N'])
        logs.writerow(['G','D2','D3','D5','D7','C2','C3','C5','C7','C_above7','V_P+','V_P-','V_F+','V_F-'])
        for key in order:
            i,j,d,m,_=groups[key]
            mp.mp.dps=52
            Dp,Cp=zip(*(small(key,p,int(fine)) for p in S))
            tail=product(key,B,K)
            Cmass=mp.fprod(Cp)*tail
            Dmass=mp.fprod(Dp)/mp.zeta(i+j)/mp.fprod(1-mp.mpf(p)**(-i-j) for p in S)
            mp.mp.dps=74
            V=areas(key,True,n)
            C=[v*Cmass/m for v in V]
            W=[None,None]
            if key=='1':
                cD=mp.sqrt(3)*(1+mp.sqrt(3))*mp.beta(mp.mpf(1)/6,mp.mpf(1)/2)/(30*mp.zeta(10))
                assert abs(sum(V)*Dmass-cD)<mp.mpf('1e-13')
                data=[None]*6+[cD,sum(C)]
            else:
                if key in ('2','3','4','6'):
                    mp.mp.dps=48 if fine else 40
                    A=[];D=[]
                    for sign in (1,-1):
                        rs=[coeff(int(key),sign,delta) for delta in (-1,1)]
                        av,bv=map(sum,zip(*rs))
                        A.append(av);D.append(bv)
                    if key=='3':
                        third=mp.mpf(1)/3
                        assert abs(V[0]-mp.beta(third,third)/6)<mp.mpf('1e-15')
                        assert abs(V[1]-2*V[0])<mp.mpf('1e-15')
                        assert abs(D[1]-D[0]-mp.pi*mp.sqrt(3)/(4*mp.zeta(4)))<mp.mpf('1e-16')
                    if key in ('2','4','6'):
                        expected={'2':mp.mpf(17)/8,'4':mp.mpf(9)/8,'6':mp.mpf(5)/4}[key]
                        assert abs(Dmass*mp.zeta(i+j)-expected)<mp.mpf('1e-20')
                else:
                    W=areas(key,False,n)
                    A=[0,0];D=[w*Dmass/m for w in W]
                if 'x' in key:assert C[1]==D[1]==0
                data=A+D+C+[None,None]
            logs.writerow([key]+list(map(fmt,list(Dp)+list(Cp)+[tail]+V+W)))
            table.writerow([key]+list(map(fmt,data)))
            print(key,*(fmt(x) for x in data),flush=True)
            c.flush();f.flush()
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fine',action='store_true')
    run(parser.parse_args().fine)
