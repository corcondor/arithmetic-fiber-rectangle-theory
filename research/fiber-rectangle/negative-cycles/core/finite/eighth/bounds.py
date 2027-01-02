"""Two-stage arithmetic certificate. Read files from the eighth directory."""
import sys
from math import prod,comb,isqrt
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
from decimal import Decimal, localcontext
import subprocess


def read():
    if not __debug__:
        raise ValueError("Use assertions")
    lead=dict(tuple(map(int,l.split())) for l in Path("../sixth/lead.txt").read_text().splitlines())
    data={}
    for name in ("../sixth/spectrum.txt","../seventh/primes.txt","primes.txt"):
        for l in Path(name).read_text().splitlines():
            a,b=l.split('|')
            p,g,d,h,*u=map(int,a.split())
            w=list(map(int,b.split()))
            assert 0<=g<p and d==p-(p+1)//3 and h==lead[p]!=0
            assert u==sorted(set(u)) and w==sorted(set(w)) and p not in data
            assert all(1<=j<p-1 for j in u+w)
            data[p]=set(u),set(w)
    assert list(data)==[p for p in range(5,10001) if all(p%i for i in range(2,isqrt(p)+1))]
    return data


def row(p,r):
    b=2
    while p**b<10**35:
        b+=1
    return p,r,b


def required(data):
    return [row(p,next(iter(u))) for p,(u,w) in data.items() if p>=157 and len(u)==1 and not w]


def root(p,r,b,*values):
    assert 2<=b<p and len(values)==b and all(0<=v<p**b for v in values)
    assert values[0]%p==0
    # Newton interpolation modulo p^b. Denominators up to (b-1)! are units.
    t=list(values)
    dif=[]
    for j in range(b):
        assert t[0]%p**j==0
        dif.append(t[0]//p)
        t=[y-x for x,y in zip(t,t[1:])]
    if dif[1]%p==0:
        if dif[0]%p:
            return -1
        return None
    def G(x):
        return sum(c*comb(x,j) for j,c in enumerate(dif))
    a=0
    for i in range(b-1):
        y=G(a)
        assert y%p**i==0
        a+=(-y//p**i*pow(dif[1],-1,p)%p)*p**i
        assert G(a)%p**(i+1)==0
    assert a<p**(b-1)
    return r+a*p


def extract(data,rows):
    exact=prod(p for p,(u,w) in data.items() if not u and not w)
    branches=[]
    assert [tuple(l[:3]) for l in rows]==required(data)
    for l in rows:
        p,r,b=l[:3]
        a=root(*l)
        if a is None: continue
        if a==-1: exact*=p
        else: branches.append((p,p**b,a))
    return exact,branches


def grouping(branches,h,t):
    # Contiguous blocks of nearly equal sizes, ordered by increasing p.
    n=len(branches)
    return [(branches[i*n//h:(i+1)*n//h],t) for i in range(h)]


def threshold(exact,parts):
    return exact*prod(prod(p for p,_,_ in block[:len(block)-t+1]) for block,t in parts)


def proof(exact,branches,exe):
    limit=10**420
    parts=grouping(branches,8,12)
    print("ordinary tests",len(branches),"direct product",exact)
    print("bound",limit)
    lines=[f"{limit} {exact} {len(parts)}"]
    for block,t in parts:
        assert t<=len(block) and prod(sorted(q for p,q,a in block)[:t])>limit
        lines.append(f"{len(block)} {t}")
        lines.extend(f"{q} {a}" for p,q,a in block)
    child=subprocess.run([exe],input="\n".join(lines)+"\n",text=True,stdout=subprocess.PIPE,check=True)
    answer=child.stdout.splitlines()
    assert len(answer)==len(parts)
    count=0
    for (block,t),line in zip(parts,answer):
        n,small=map(int,line.split())
        assert n==comb(len(block),t)
        count+=n
        print("primes",block[0][0],block[-1][0],"size",len(block),"tested",n,
              "inside",small,"forced",len(block)-t+1)
    lower=threshold(exact,parts)
    print("total subsets",count)
    print("forced minimum",lower)
    assert lower>limit*(limit+1)
    print("no positive integer zero through",limit)


if __name__=="__main__":
    data=read()
    rows=[list(map(int,l.split())) for l in Path("digits.txt").read_text().splitlines()]
    exact,branches=extract(data,rows)
    print("input rows",len(rows),"lifted",len(branches))
    proof(exact,branches,sys.argv[1] if len(sys.argv)>1 else "./groups")
