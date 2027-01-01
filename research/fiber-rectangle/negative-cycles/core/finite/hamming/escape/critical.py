"""Verify the two-adic data by coefficient extraction in Y=1-z, x=z(1-z).
Python >= 3.10. The whole h and the two leading summands are computed separately.
"""
import laurent as l
from laurent import Poly, expand
from collections import Counter
from functools import lru_cache
from math import factorial
if not __debug__:
    raise SystemExit("Enable assertions")

WID=18
MOD=1<<WID

def v(n):
    return (n&-n).bit_length()-1 if n else 10**6


@lru_cache(None)
def static():
    H,z,w,V,dx=expand(WID,0)
    W=z*w
    f=W
    for j in range(3):
        f=W*dx(f)
    C=f
    for j in range(WID):
        C=f-2*dx(W*W*W*dx(C))
    assert C==f-2*dx(W*W*W*dx(C))
    return f,C


def coeff(A,T,n):
    """Sum A[j] binom(T-j,n) mod 2^WID. Shared falling products."""
    a,b=min(A),max(A)
    assert n+b-a < (1<<14)
    # A shift by 2^(WID+14) preserves binomials by Vandermonde.
    t=(T%(1<<(WID+14)))+(1<<(WID+14))
    def prefix(start, length):
        u,d=[1],[0]
        for i in range(start,start+length):
            e=v(i)
            u.append(u[-1]*(i>>e)%MOD)
            d.append(d[-1]+e)
        return u,d
    u,d=prefix(t-b-n+1,b-a+n)
    den=factorial(n)
    e=v(den)
    inv=pow(den>>e,-1,MOD)
    out=0
    for j,c in A.items():
        i=b-j
        out+=c*u[i+n]*pow(u[i],-1,MOD)*inv << (d[i+n]-d[i]-e)
    return out%MOD


def calc(b,r):
    D=1<<b
    m=20*D*D+r*D
    f,C=static()
    H,z,w,V,dx=expand(23,m)
    assert m.bit_length()<=13 and 23+2*b+1>=WID+m.bit_length()-1
    R=H.get(0,0)
    lam=2*m*m*(m+1)*R
    T=Poly(0)
    for j,c in H.items():
        if j:
            d=j&-j
            assert 2*c%d==0 and abs(j)<128
            T+=(Poly({j:1})-1)*((2*c//d)*pow(j//d,-1,MOD))
    y=Poly({1:1})
    q=y*z*dx(V)+2*m*m*(m+1)*V*V
    G=1-2*((3*m*m+2*m)*V-(3*m+1)*q+y*z*dx(q)+2*m*m*(m+1)*V*q)
    assert V==z*w*w*w*Poly({-2:1})*G
    l.mod=MOD
    T=T*((m//D)**2*(m+1))
    exp=power=Poly(1)
    j=1
    while j*(2*b-1)+1<WID:
        power=power*T
        den=factorial(j)
        e=v(den)
        exp+=power*((1<<(2*b*j-e))*pow(den>>e,-1,MOD))
        j+=1
    J=1-2*z
    c=coeff(J*C*(1-2*m*(m+1)*V)*exp,2*m-lam,m)
    shift=m.bit_count()-1
    assert c and not c% (1<<shift)
    odd=factorial(m)>>(m-m.bit_count())
    h=(c>>shift)*odd%(1<<(WID-shift))
    assert h
    if b==3 and r in (3,21):
        tot=0
        for k in (D*r,D*r+4*D*D):
            zc=coeff(J*G*exp,2*(m-k)-lam,m-k)
            f_k=coeff(J*f,2*k,k)
            tot+=zc*f_k*(m+1)*pow(k+1,-1,MOD)
        assert tot%MOD
        print('b, r, paired valuation',b,r,v(tot%MOD)-shift)
    return h


if __name__=='__main__':
    print('R(0), R(256) mod 65536')
    a,c=[expand(16,m)[0][0] for m in (0,256)]
    assert (a,c)==(33940,50324)
    print(a,c)
    for b in (2,3,4):
        h={r:calc(b,r) for r in range(1,4<<b,2)}
        hist=Counter(v(z) for z in h.values())
        print(b,sorted(hist.items()),[(r,v(z)) for r,z in h.items() if v(z)>=b+2])
        if b==2:
            assert hist=={1:8}
        if b==3:
            assert hist=={2:8,3:4,4:2,5:1,6:1}
            print('h(1), h(17) mod 16',h[1]%16,h[17]%16)
            assert v(h[17]-h[1])==3
        if b==4:
            assert hist=={2:16,3:8,4:4,5:2,6:1,9:1}
        if b>=3:
            assert all(v(h[r+4]-h[r])==2 for r in h if r+4 in h)
