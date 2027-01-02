"""Finite-size separation of the universal second coefficient from the table term.
Run python paths.py in the second directory. Standard library only.
Integer bounds cover actual DP ratios. Decimal constants and extrapolation are diagnostic.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from finite_dp import PI, SCALE, histogram, bounds, dec, extrap
from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from math import factorial

def data(h,N,kind):
    H=[histogram(h,sg,N,kind=='mixed') for sg in (1,-1)]
    db=2**(h-1)*factorial(h-1)*factorial(h//2-1)
    d=Q(-8,N) if h==2 else Q(0)
    if kind=='repeat':
        # Repeat both two-row parity blocks k times, append one all-minus column.
        assert h==2
        k=(N-1)//2
        H=[Counter({0:N}),Counter({2:k,-2:k,0:1})]
        db*=k
        d*=k
    vp,vm=[Q(sum(x*x*n for x,n in hist.items()),N) for hist in H]
    assert vp-vm==d
    nu=(vp+vm)/2
    eta=(vp*vp+vm*vm)/2
    p,m=map(bounds,H)
    def scaled(x,y):
        return Q(N**h*(x-y),SCALE*db),Q(2*N**h*(x-y),db*(x+y))
    lo=scaled(p[0],m[1]);hi=scaled(p[1],m[0])
    assert all(0 <= (v-u)*N*N < Q(1,10**22) for u,v in zip(lo,hi))
    return [dec((x+y)/2) for x,y in zip(lo,hi)]+[dec(x) for x in (nu,eta,d)]

def main():
    with localcontext() as ctx:
        ctx.prec=58
        Z={2:PI**2/6,3:D('1.20205690315959428539973816151144999076498629234049888179227'),
           4:PI**4/90,5:D('1.03692775514336992633136548645703416805708091950191281197419'),
           6:PI**6/945,7:D('1.00834927738192282683979754984979675959986356056523870641728'),8:PI**8/9450}
        z=Z[2]
        for h,kind,last in ((2,'constant',15),(4,'constant',15),(6,'constant',12),
                            (2,'repeat',10),(2,'mixed',10),(4,'mixed',10)):
            a=h//2
            C=D((-1)**a*2*h)/factorial(a-1)
            L=C*Z[h]/a
            K={2:4-4*z,4:48*Z[4]-16*z-16*Z[3],
               6:-153*Z[6]+72*Z[4]+24*z*Z[3]+24*Z[5]}[h]
            k=4*(Z[h]+a*Z[h+1]-(a+1)*Z[h+2])
            single=C*h*(h+1)*(h+2)*Z[h+2]/(6*(a+1))
            print('h',h,kind,'C k',f'{C*k:.12f}')
            print('N      raw second        contrast second   theta from raw   theta from contrast')
            raw,hat,th,thh={},{},{},{}
            for j in range(last-5,last+1):
                N=2**j+1
                R,Rhat,nu,eta,d=data(h,N,kind)
                raw[N]=N*(N*(R-L)-K-L*z*nu)
                hat[N]=N*(N*(Rhat-L)-K)
                table=C*k*nu-L*z*z*d*d/12
                th[N]=(raw[N]-table-single-K*z*nu-L*((z-1)*nu+z*z*eta/2))/C
                thh[N]=(hat[N]-table-single)/C
                print(f'{N:5d} {raw[N]:17.10f} {hat[N]:17.10f} {th[N]:17.10f} {thh[N]:17.10f}',flush=True)
            print('extrapolated',*(f'{extrap(t):.11f}' for t in (raw,hat,th,thh)),flush=True)
if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    main()
