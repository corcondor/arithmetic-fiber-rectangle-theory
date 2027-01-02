"""Check what happens without balanced row sums. Energy unit J."""
from fractions import Fraction as Q
from itertools import product
from math import prod
if not __debug__: raise ValueError("enable assertions")

def gap(sign,w,v):
    h=len(w)
    C=[x for x in product((-1,1),repeat=h) if prod(x)==sign]+[w]*v
    n=h+len(C)
    s=w+(1,)*len(C)
    def bond(i,j):
        if j<h:return -1
        if i>=h:return 1
        return C[j-h][i]
    A=[[0]*n for _ in s]
    for i in range(n):
        for j in range(i+1,n):
            A[j][i]=A[i][j]=s[i]*s[j]*bond(i,j)
    M=2**n
    e=[0]*M
    t=[Q(0)]*M
    t[0]=Q(1)
    for b in range(1,M):
        i=(b&-b).bit_length()-1
        a=b-(1<<i)
        e[b]=e[a]+2*sum(x*(-1 if a>>j&1 else 1) for j,x in enumerate(A[i]))
        t[b]=sum(t[b^(1<<j)] for j in range(n) if b>>j&1)
        if b<M-1:
            assert e[b]>0
            t[b]/=e[b]
    assert e[-1]==0
    return -sum(map(sum,A))//2,min(e[1:-1]),2*t[-1]
w=(1,1,1,-1)
for v in (2,3):
    a,b=[gap(s,w,v) for s in (1,-1)]
    assert a[:2]==b[:2]==((-53,2) if v==2 else (-67,4))
    change=a[2]/b[2]-1
    assert (1 if v==2 else -1)*change>0
    print("spins",12+v,"padding",v,"minimum",a[0],"isolation",a[1])
    print("gamma+ =",a[2])
    print("gamma- =",b[2])
    print("relative difference x 10^12 rounded",round(10**12*change))
