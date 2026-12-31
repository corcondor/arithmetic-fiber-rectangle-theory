"""Verify 311 directly with the triangular operator, then the 24 seeds.
No precomputed L-values or external software used. Python >=3.10.
"""
from pathlib import Path
from math import isqrt,gcd
from ast import literal_eval
here=Path(__file__).parent

def original(N,p=None):
    def reduce(v):return v%p if p else v
    w=[0,1]
    v=[0,1]
    for k in range(2,N+1):
        w.append(reduce(sum((1-2*i)*v[i]*w[k-i] for i in range(1,k))))
        S=sum(w[i]*w[k+1-i] for i in range(1,k+1))
        assert ((k+1)*S)%2==0
        v.append(reduce((k+1)*S//2))
    ww=[0,0]+[reduce(sum(w[i]*w[k-i] for i in range(1,k))) for k in range(2,N+2)]
    K=[0]+[reduce(sum(w[i]*ww[k+2-i] for i in range(1,k+1))) for k in range(1,N+1)]
    B=v[:]
    for _ in range(2):
        B=[0]+[reduce(sum(i*B[i]*w[k+1-i] for i in range(1,k+1))) for k in range(1,N+1)]
    L=[0]
    for i in range(1,N+1):
        L.append(reduce(B[i]*4**(i-1)))
        C=[reduce(j*j*b) for j,b in enumerate(B)]
        for j in range(N,i,-1):
            z=sum(C[u]*K[j-u] for u in range(i,j))
            B[j]=reduce((j-i)*B[j]+2*(j+1)*z)
    return L

def prime(n):
    return n>1 and all(n%j for j in range(2,isqrt(n)+1))

def anchors():
    primes={p for p in range(2,98) if prime(p)}
    for row in (here/'Pock.txt').read_text().splitlines():
        n,a,*qs=map(int,row.split())
        assert n>97 and pow(a,n-1,n)==1
        rem=n-1
        for q in qs:
            assert q in primes and rem%q==0
            assert gcd(pow(a,(n-1)//q,n)-1,n)==1
            while rem%q==0:rem//=q
        assert ((n-1)//rem)**2>n
        primes.add(n)
    L=original(24)
    assert L[1:6]==[1,-36,1728,144000,35500032]
    factors={}
    for row in (here/'anchorparts.txt').read_text().splitlines():
        r,raw=row.split(' ',1)
        r=int(r)
        assert r==len(factors)+1
        factors[r]=set(literal_eval(raw))
        x=abs(L[r])*210*r*(r+1)
        assert x
        for p in factors[r]:
            assert p in primes and x%p==0
            while x%p==0:x//=p
        assert x==1
    assert len(factors)==24
    return L,factors

if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions enabled')
    p=311
    assert prime(p)
    L=original(2*p-2,p)
    zeros=[j for j in range(1,len(L)) if not L[j]]
    print('zero residues in L_1,...,L_620 modulo 311:',zeros)
    assert all(L[r] and L[r+p] for r in range(1,p-1))
    T,factors=anchors()
    assert all(T[r]%p==L[r] for r in factors)
    for r in (1,2,3,4,5,9,24):
        assert pow(-r,155,p)==pow(-1-r,155,p)==310
        assert all(pow(q,155,p)==1 for q in factors[r])
        print('r:',r,'L_r:',T[r],'split factors of 210*r*(r+1)*|L_r|:',sorted(factors[r]))
    bad=[q for q in range(2,26) if prime(q) and pow(q,155,311)!=1]
    assert bad==[11,17,19,23]
    for q in bad:
        y=24%q
        Y=original(q+y,q)
        assert 0<y<q-1 and Y[y] and Y[q+y]
        print('excluded small prime, r mod q, L_{24 mod q}, L_{q+(24 mod q)} mod q:',q,y,Y[y],Y[q+y])
    print('PASS')
