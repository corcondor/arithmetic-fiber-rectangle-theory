"""Certify truncation and contraction intervals, Python 3.10+, standard library."""
from fractions import Fraction as Q
from itertools import accumulate
from math import comb,factorial,prod
from pathlib import Path
import sys
if not __debug__:
    raise RuntimeError("enable assertions")

def disp(x,k):
    t=round(abs(x)*10**k)
    return ("-" if x<0 else "")+str(t//10**k)+"."+str(t%10**k).zfill(k)

def same(x,y,k):
    assert x<=y and disp(x,k)==disp(y,k)
    return disp(x,k)

def scientific(x,y,d):
    e=0
    while max(abs(x),abs(y))<1:
        e+=1
        x*=10
        y*=10
    return same(x,y,d-1)+'e-'+str(e)

def charge_bound(h,n,sign,K,scan=False):
    charges=[0]*(n-2**(h-1))
    for i in range(h+1):
        if (-1)**(i+h//2)==sign:
            charges += [h-2*i]*comb(h,i)
    assert len(charges)==n and sum(charges)==0 and sorted(charges)==sorted(-v for v in charges)
    # Round each deterministic majorant upward on a fine rational grid.
    L=10**12
    b=[-((x*L)//(i*(n-i))) for i,x in enumerate(accumulate(sorted(charges)),1) if i<n]
    assert min(b)>=0 and max(b)<L
    M1=Q(sum(b),L)
    M2=Q(sum(x*x for x in b),L*L)
    if scan: return M1,M2,Q(max(b),L)
    assert M1/(2*(2*K+1))+2*M2<Q(1,4)
    return M1,M2

def read(path):
    header,*rows=Path(path).read_text().splitlines()
    _,h,n,K,bits=header.split()
    h,n,K,bits=map(int,(h,n,K,bits))
    assert len(rows)==K and K>=h//2 and n>=2*K
    print("h N total spins",h,n,h+n,"degree",2*K,"fraction bits",bits)
    for s in (1,-1):
        M1,M2=charge_bound(h,n,s,K)
        print("majorants",s,"sum",M1,"sum of squares",M2)
    low=[Q(1),Q(1)]
    high=low[:]
    for i,row in enumerate(rows,1):
        j,d,x,dx,y,dy=map(int,row.split())
        assert j==2*i and d==2**(2*bits)*prod(range(n-2*i+1,n+1))
        assert x>=dx>=0 and y>=dy>=0
        if j<h:assert x==y
        if j==h:
            print("first difference",scientific(Q(x-y-dx-dy,d),Q(x-y+dx+dy,d),14))
        for u,(v,w) in enumerate(((x,dx),(y,dy))):
            low[u]+=Q(v-w,d)
            high[u]+=Q(v+w,d)
            if i==K:high[u]+=Q(v+w,3*d)
    for i in range(2):print("F"+("+" if i==0 else "-"),same(low[i],high[i],{10:32,12:40,14:48}[h]))
    a=h//2
    db=2**(h-1)*factorial(h-1)*factorial(a-1)
    print("cycle difference",db)
    left=low[0]-high[1];right=high[0]-low[1]
    assert min((-1)**a*left,(-1)**a*right)>0
    print("difference",scientific(left,right,9))
    print("percent",scientific(100*left/high[1],100*right/low[1],9))
    C=Q(2*n**h,db)
    l=C*left/(low[0]+high[1])
    r=C*right/(high[0]+low[1])
    print("R",same(l,r,10))
    if n%2:
        factor=Q((-1)**a*factorial(a-1),h)*prod(Q(n+2*j-h-1,n) for j in range(h+1))
        print("X",same(*sorted((l*factor,r*factor)),8))
    print("F difference exact rational lower and upper endpoints")
    print(left)
    print(right)

if __name__=="__main__":
    for path in sys.argv[1:]:
        read(path)
