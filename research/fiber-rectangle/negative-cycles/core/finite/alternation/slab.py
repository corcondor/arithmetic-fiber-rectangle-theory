"""Check interval polynomials from slab.cpp with rational arithmetic."""
import sys
from fractions import Fraction as Q
from math import isqrt
if not __debug__:
    raise RuntimeError("Enable assertions")
params=[(6,12,512,112),(8,16,512,128),(10,18,512,128),
        (12,22,2048,144),(14,26,8192,156)]
def bounds(line,r,bits):
    a=[Q(int(t),1<<bits) for t in line.split()]
    assert len(a)==4*(r+1)
    assert all(0<=x<=y for x,y in zip(a[::2],a[1::2]))
    err=a[-1]+a[-3]
    lo=a[0]-a[3]-err+sum(min(0,a[i]-a[i+3]) for i in range(4,4*r,4))
    hi=a[1]-a[2]+err+sum(max(0,a[i+1]-a[i+2]) for i in range(4,4*r,4))
    assert lo<=hi
    return lo,hi
def fmt(x,up=False):
    v=-((-x*10**12)//1) if up else (x*10**12)//1
    return ('-' if v<0 else '')+str(abs(v)//10**12)+'.'+str(abs(v)%10**12).zfill(12)
def check(file,param):
    with open(file) as f:
        h,D,m,J,r,bits=map(int,next(f).split())
        assert (h,D,m,J)==param and (r,bits)==(12,224)
        assert 2*D<=J and 2*J<=m and m>=2**(h-1)
        U=Q(2*h,m)
        B=isqrt(4*h)+1
        assert U<1 and B**2>=4*h
        # Equation (2) and the ratio test of contract.md, sqrt(1/2) < 71/100
        assert (Q(B,D+1)*Q(71,100)+2*B*U/(D+1)+2*U**2)<Q(1,2)
        print("h =",h,"N >=",m,"D =",D,"J =",J,"R =",r,"bits =",bits)
        for b in range(2):
            print("  N % 2 =",b)
            s=0
            for d in range(h,D+1,2):
                lo,hi=bounds(next(f),r,bits)
                print("    E-O",d,fmt(lo),fmt(hi,True))
                s+=lo if d==h else min(0,lo)
            _,tail=bounds(next(f),r,bits)
            assert tail>0 and s-tail>Q(1,10)
            print("    O upper",D,fmt(tail,True))
            print("    uniform lower",fmt(s-tail))
        assert not f.read().strip()
if __name__=="__main__":
    assert len(sys.argv)==len(params)+1
    for path,param in zip(sys.argv[1:],params):
        check(path,param)
