"""Exact bounds on coefficients in the power sums."""
from fractions import Fraction as Q
from math import factorial,comb
from functools import cache
from itertools import accumulate
import sys
if not __debug__: raise ValueError("enable assertions")
@cache
def parity(h,i,s):
    return sum(comb(h,j)*(h-2*j)**i for j in range(s,h+1,2))
def read(path):
    rows=[]
    with open(path) as f:
        for s in f:
            if s.startswith('N '):
                if rows:yield head,rows
                head=tuple(map(int,s.split()[1:]))
                rows=[]
            else:
                p,l,u=s.split()
                parts=tuple(map(int,p[:-1].split(',')))
                lo,hi=map(lambda x:Q(int(x),2**192),(l,u))
                assert lo<=hi
                rows.append((parts,lo,hi))
    if rows:yield head,rows

def estimate(head,rows,h):
    m,D,J,b,r=head
    M=2**(h-1)
    assert m>=M and D>2*h
    c=M*(h-1)
    @cache
    def amp(k,l):
        assert k>=l
        v=Q(1,m)
        if J and k>0:v=min(v,Q((k-l)*h,k*c))
        return v**(k-l)*(1-v*c/h)**l
    diff=[0]*(D+1)
    lead=0
    tail=0
    scale=2**h*factorial(h-1)
    for p,lo,hi in rows:
        d=sum(p)
        if d<h:continue
        odd=any(j%2 for j in p)
        if p[-1]>=h:
            if d==h:
                assert p==(h,)
                lead=lo*h
            else:
                wt=max(0,-lo,hi if odd else 0)
                if wt:
                    v=sum((parity(h,j,0)-parity(h,j,1))*h**(d-j) for j in p if j>=h)
                    diff[d]+=wt*amp(d-h,len(p)-1)*v/scale
        if d==D:
            wt=max(0,hi,-lo if odd else 0)
            tail+=wt*amp(d-h,len(p))*h**d/scale
    if J:
        B=Q(14*h,10);U=Q(2*h,m);V=h*h*(Q(2,m)+Q(2,m*m))
    else:
        q=[h]*((m-M)//2)+[-h]*((m-M)//2)+[0]*((m-M)%2)
        for j in range(1,h+1,2):q.extend([h-2*j]*comb(h,j))
        assert len(q)==m and sum(q)==0
        u=[Q(z,t*(m-t)) for t,z in enumerate(accumulate(sorted(q,reverse=True)),1) if t<m]
        B=sum(u);V=sum(x*x for x in u);U=max(u)
    def ok(t):
        return B*t/(D+1)+min(2*V,2*V/(D+1)+2*U*U)<t*t
    assert ok(1)
    a,b0=0,1024
    while b0-a>1:
        t=(a+b0)//2
        if ok(Q(t,1024)):b0=t
        else:a=t
    rho=Q(b0,1024)**2
    e=tail*rho/(1-rho)
    res=lead-sum(diff)-e
    return res

@cache
def expected(d,a=2):
    if not d:return {()}
    return {(v,)+p for v in range(a,d+1) for p in expected(d-v,v)}

def summary(target,heads,classes):
    best={}
    seen=[]
    for head,rows in read(target):
        m,D,J,b,r=head
        seen.append(head)
        parts={p for p,l,u in rows}
        assert len(parts)==len(rows)
        assert parts==set.union(*(expected(d) for d in range(6,D+1,2)))
        for h in classes:
            z=estimate(head,rows,h)
            assert z>1
            best[h]=min(best.get(h,(z,m,b)),(z,m,b))
    assert heads==seen
    print("N",heads[0][0],"+" if J else ".. "+str(heads[-1][0]),"D",D,"J",J,"R",r,"cases",len(heads))
    for h,(v,m,b) in best.items():
        print(" h",h,"minimum lower bound (floor x 10^9)",(10**9*v)//1,"at",("parity "+str(b)) if J else "N="+str(m))

if __name__=="__main__":
    a,b,c,d=sys.argv[1:]
    summary(a,[(i,20,0,0,0) for i in range(32,128)],[6])
    summary(b,[(i,24,0,0,0) for i in range(128,512)],[6,8])
    summary(c,[(512,26,148,i,9) for i in range(2)],[6,8,10])
    summary(d,[(2048,30,160,i,9) for i in range(2)],[12])
