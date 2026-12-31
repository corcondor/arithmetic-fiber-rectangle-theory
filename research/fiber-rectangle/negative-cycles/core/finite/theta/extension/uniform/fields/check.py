"""Certify fixed fields and finite exceptional counts. Standard Python 3.10+."""
from pathlib import Path
from math import isqrt,prod
import sys
here=Path(__file__).resolve().parent
base=here.parents[1]/'classarith'
sys.path.insert(0,str(base))
from direct_311 import original
from check import F,Z,seeds,leg
if not __debug__:raise ValueError("Keep assertions enabled")
N=10**7
L=original(120)
assert all(L[1:])
assert all(t[5]=={0,3,4} for t in Z)
rows=[r for r in range(1,61) if r%5 in (0,3,4)]
primes=bytearray(b'\1')*(N+1)
primes[:2]=b'\0\0'
for i in range(2,isqrt(N)+1):
    if primes[i]:primes[i*i::i]=b'\0'*((N-i*i)//i+1)
S={};C={};D={}
for r in rows+[u+60 for u in rows]:
    T=Z[r%2]
    S[r]={2,3}|{p for p in T if r%p in T[p]}
    if r<=24:S[r].update(seeds[r]-T.keys())
    C[r]=abs(L[r])
    for p in S[r]|set(T):
        while C[r]%p==0:C[r]//=p
    assert r>24 or C[r]==1
todo=[r for r in C if C[r]>1]
for p in range(10001,N+1,2):
    if not primes[p]:continue
    for r in todo:
        if C[r]%p==0:
            S[r].add(p)
            while C[r]%p==0:C[r]//=p
for r,c in C.items():
    power=N+1;d=0
    while power<=c:d+=1;power*=N+1
    assert (N+1)**d<=c<(N+1)**(d+1)
    D[r]=d
def field(r):
    I=[r,r+60]
    bad=S[r]|S[r+60]
    Q=[q for q in F if q>max(I)+1 and q not in bad and
       all(all(leg(s-u,q)==leg(-u,q) for s in Z[r%2][q]) for u in I)]
    vec=[-1]+sorted(bad|{r,r+60})
    B={}
    def reduce(x,y):
        while x and x.bit_length() in B:
            v,z=B[x.bit_length()]
            x,y=x^v,y^z
        return x,y
    for i,q in enumerate(Q):
        x,y=reduce(sum((leg(v,q)<0)<<j for j,v in enumerate(vec)),1<<i)
        if x:B[x.bit_length()]=(x,y)
    x,y=reduce(1,0)
    assert not x
    selected=[q for i,q in enumerate(Q) if y>>i&1]
    disc=prod(selected)
    assert disc%4==3 and all(primes[q] for q in selected)
    chi=lambda v:prod(leg(v,q) for q in selected)
    assert all(chi(l)==1 for l in bad)
    for u in I:
        assert chi(-u)==-1
        assert all(leg(s-u,q)==leg(-u,q) for q in selected for s in Z[r%2][q])
    return selected,len(Q)-len(B)
def cost(r):
    d=D[r]
    return 7*d-min(d,6)
if __name__=='__main__':
    print('r D(r) D(r+60) count(r) count(r+60) dimension conductor_primes')
    dims=[]
    for r in rows:
        Q,dim=field(r)
        dims.append(dim)
        print(r,D[r],D[r+60],cost(r),cost(r+60),dim,*Q)
    print('min dimension',min(dims))
    main=sum(cost(r) for r in rows)
    pair=sum(cost(r)+cost(r+60) for r in rows)
    print('counts',main,pair,'maximum D',max(D.values()))
    assert min(dims)==69 and max(D.values())==72
    assert (main,pair)==(2542,15227)
    assert [r for r in rows if D[r]==0]==[r for r in rows if r<=24]
    print('PASS')
