"""Finite certificates for the middle dyadic band. Python 3, standard library."""
from math import comb
from fractions import Fraction
from band import precompute, test

def coeffs():
    # Each product below uses eventually 64-periodic inputs modulo 64,
    # with preperiod at most 64. For the half-square use the specified
    # integer representative of T (also exactly 64-periodic past 64).
    # The internal shifts surviving modulo 64 are multiples of 64 for
    # N=2048. For all other products modulo 32, N=1024 suffices.
    N=1024
    def periodic(a, period=64, start=64):
        assert all(a[i]==a[i-period] for i in range(start+period,len(a)))
        return a
    def mul(a,b):
        r=[]
        row=[1]
        for n in range(2*N):
            r.append(sum(c*x*y for c,x,y in zip(row,a,b[n::-1]) if c)%32)
            row=[1]+[(x+y)%32 for x,y in zip(row,row[1:])]+[1]
        return periodic(r)
    def shift(a):
        return a[1:]+[a[-64]]
    T=[0,1,31,15]+[17,17,23,7,1,17,7,7]*(N//4)
    T=T[:2*N]
    # Since T already has period 8, mod 64 multiplication uses N=1024 as well.
    S=[]
    row=[1]
    for n in range(2*N):
        raw=sum(c*x*y for c,x,y in zip(row,T,T[n::-1]) if c)%64
        assert raw%2==0
        S.append(raw//2)
        row=[1]+[(x+y)%64 for x,y in zip(row,row[1:])]+[1]
    periodic(S)
    A=mul(S,shift(T))
    D=mul(T,[i*x%32 for i,x in enumerate(shift(S))])
    assert T==[(int(i==1)+a-d)%32 for i,(a,d) in enumerate(zip(A,D))]
    tau=mul(T,S)
    b=T
    for _ in range(3):
        b=mul(T,shift(b))
    for j in range(1,len(b)):
        if j%16==0:assert b[j]%8==3
        if j%4==1:assert b[j]%4==1
    R=tau
    for m,target in enumerate((16,20,16,0,0),1):
        assert all(R[d+2*m]==target for d in range(256,len(R)-2*m,256))
        print('R',m,'at d+2m mod 32:',target)
        if m==5:
            assert not any(R)
            break
        H=[-a*(i-2*m)*(i-2*m-1)//2%32 for i,a in enumerate(R)]
        R=mul(tau,H)
    print('T equation, terminal coefficients and five products verified.')

def tiny():
    for N in range(4,8):
        row=[]
        for s in range(4):
            y=[]
            for j in range(N+1):
                h=5+sum(Fraction(12,N-i)*comb(4*j+s,4*i+s)*y[i] for i in range(j))
                y.append(h)
            r=y[-1].numerator*pow(y[-1].denominator,-1,8)%8
            assert r==4
            row.append(r)
        print('N =',N,'final residues',row)

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Use assertions")
    coeffs()
    tiny()
    data=precompute(512)
    for n in range(264,512,16):
        assert test(n,data)[1]==2
    print('The 16 indices with t=3 all have normalized valuation 2.')
