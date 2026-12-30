"""Independent checks for seed.md, with Python 3.10 or later."""
from fractions import Fraction as F
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'fourth'))
from intervals import lie

def coefficients(n):
    # W=x+W^2 W'-2xW(WW')'.  V=WW'.
    W,V = [0]*(n+1), [0]*(n+1)
    for i in range(1,n+1):
        W[i] = int(i==1)+sum((1-2*j)*W[i-j]*V[j] for j in range(1,i))
        V[i] = sum(j*W[j]*W[i+1-j] for j in range(1,i+1))
    return W

def cut(n,b):
    W=coefficients(n+1)
    def mul(f,g):
        return [sum(f[j]*g[i-j] for j in range(i+1)) for i in range(n+2)]
    W3=mul(mul(W,W),W)
    def derivative(f):
        return [j*f[j] for j in range(1,n+2)]+[0]
    B=W
    for j in range(b-2):
        B=mul(W,derivative(B))
    c=(b-5)//2
    for r in range(1,n+1):
        assert not any(B[:r])
        yield 4**(r-1)*B[r]
        # P_b - r = D-r+partial W^3 partial (2D+c)
        f=[(2*j+c)*v for j,v in enumerate(B)]
        bump=derivative(mul(W3,derivative(f)))
        B=[(j-r)*v+bump[j] for j,v in enumerate(B)]

def triple(b):
    u,v=2**(b-1),3**(b-1)
    return (1,-4*u+6*b-2,192*v-(128*b+448)*u+96*b*b+224*b+64)

def faces():
    for a in range(1,6):
        for c in range(1,6):
            u,v,t=a*a,c*c,(a+c)**2
            def phi(d):
                return (t-u)*v**d+(u-v)*t**d+(v-t)*u**d
            for d in range(2,21):
                h=sum(u**i*v**j*t**(d-2-i-j) for i in range(d-1)
                      for j in range(d-1-i))
                assert h>0 and phi(d)==phi(2)*h
    print('25 ordered real gap pairs through b=41')

def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    faces()
    previous=None
    print('b L1 L2 L3 Q')
    for b in range(3,258,2):
        n=20 if b<=33 else 3
        values=list(cut(n,b))
        assert values==[lead for i,lead,second in lie(n,b)]
        A,B,C=triple(b)
        assert values[:3]==[A,B,C]
        a,d,e=triple(b+2)
        assert -d+4*B==18*(b-1)
        u,v=2**(b-1),3**(b-1)
        assert e-C==1536*v-(384*b+2368)*u+384*b+832
        assert 16*C-e==1344*v-(1536*b+4352)*u+1440*b*b+2976*b+128
        if b==3:continue
        d=(b-1)//2
        h=sum((d-1-i)*4**i for i in range(d-1))
        assert 36*h==-B and (C==1728*h*h if b==5 else 0<C<1728*h*h)
        ratio=F(C,B*B)
        assert B<0<C<e and (previous is None or ratio<previous)
        if b>=7:assert e<16*C
        previous=ratio
        if b<=13:print(b,A,B,C,ratio)
    print('operator and grid match for 3 <= odd b <= 33 to depth 20')
    print('operator, grid and formulas match for 3 <= odd b <= 257 to depth 3')

if __name__=='__main__':main()
