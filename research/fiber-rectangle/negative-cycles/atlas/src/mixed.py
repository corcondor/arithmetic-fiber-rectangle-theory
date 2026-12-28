"""Highest mixed term of negative cycle counts. Finite checks of the
combinatorial expansion, the single exceptional row number, and its repair."""
from math import comb as C, factorial as F, perm, prod
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from rectangles import injections
import sys
if not __debug__: raise RuntimeError("Keep assertions enabled.")
from collections import Counter
from functools import lru_cache
# terms p^P hpoly=(1-h)^t d^D k^K e^E / Q^j
W=[(1,0,0,1,0,0,0),(1,0,0,1,2,0,1),(2,0,1,0,1,1,1),(1,1,0,0,0,2,1)]
def mul(A,B):
    return [(a[0]*b[0],*(i+j for i,j in zip(a[1:],b[1:]))) for a in A for b in B]
G=mul(W,[(-1,1,0,0,0,0,1)])
H=W+mul(W,[(v[0]*Q(1,2),*v[1:]) for v in W])
@lru_cache(None)
def scalar(R,n,l,vec):
    # fixed signed set of l positions. Others use even operator.
    z=0
    for c,p,t,d,k,e,j in vec:
        if k+e<l or (k+e-l)%2 or e>l: continue
        u=(k+e-l)//2
        if u>n-l: continue
        # u pairs contribute K twice, l-e pairs contribute hk; e produce e.
        assert j>=1
        factor=c*2**l*(-1)**(u+l-e)*C(n-l,u)*C(l,e)*F(e)*F(k)
        for v in range(n-l-u+1):
            # v d, n-l-u-v h^2. d + b = v
            b=v-d
            if b<0 or p+b>R-2*n+e+v:continue
            w=n-l-u-v
            r=2*w+l-e
            q=2*(j+b)-t
            assert q>0 and r+2*v+2*e+k==2*n
            z+=factor*C(n-l-u,v)*2**v*(-1)**w*F(v)*F(r)*C(j+b-1,b)*C(q+r-1,r)*perm(R-2*n+v+e,p+b)
    assert int(z)==z
    return int(z)
def vals(s):
    R=3*s-3
    return [scalar(R,n,l,tuple(v)) for n,l,v in [(s-1,2,G),(s,2,H),(s,4,H)]]
def words(s):
    def rec(t):
        if len(t)==2*s:
            yield t
        for j in range(s):
            if t.count(j)<2:yield from rec(t+(j,))
    return list(rec(()))
def shape(t):
    p=[0];result=[]
    for u in t:
        if u not in p:p+=[i^u for i in p]
        result.append(p.index(u))
    return tuple(result)
def norm(t):
    return shape(tuple((x^t[0])&3 for x in t)),shape(tuple((x^t[0])>>2 for x in t))
@lru_cache(None)
def hist(s):
    return Counter((tuple(sorted((tuple(sorted((p[2*i],p[2*i-1]))) for i in range(s)))),tuple(sorted((tuple(sorted((p[2*i],p[2*i+1]))) for i in range(s))))) for p in words(s))
@lru_cache(None)
def calc(left,right):
    s=len(left)
    z=0
    for (u,v),cnt in hist(s).items():
        z+=cnt*injections(4,tuple(sorted(left[i]^left[j] for i,j in u)))*injections(4,tuple(sorted(right[i]^right[j] for i,j in v)))
    assert z%(2*s)==0
    return z//(2*s)
def val(t):
    return calc(*norm(t))
def all8(s):
    h=Counter()
    for a in combinations(range(1,16),4):
        if 8 not in shape(a):continue
        fs=(0,)+a
        h[tuple(sorted(val(t) for t in combinations(fs,s)))]+=1
    assert sum(h.values())==840 and all(0 not in t for t in h)
    print('8 rows',s,'axes',sum(h.values()),'bases',len(h),'profiles')
    t=Counter(val(u) for u in combinations((0,1,2,4,8),s))
    assert t==(Counter({960:2,-64:8}) if s==3 else Counter({-832:5}))
    print('standard',sorted(t.items()))

def standard(r,s):
    return sum((-1)**(s-l)*C(2*s,2*l)*perm(s,l)*2**l*F(2*s-2*l)*perm(r-2*s+l,l)
               for l in range(s+1))//(2*s)

def formula(s):
    x=Q((-1)**((s+1)//2)*2*F(2*s-1),(s-2)*(2*s-1))
    return [x,-x*2*(3*s-8)/((s-1)*(2*s-3)),
            -x*24*(s-3)/((s-2)*(s-1)*(2*s-3))]

def fixed(s,p,b):
    a=s-p-b
    x,y,z=formula(s)
    if p:return -2*a*b*x
    return -2*(a*b*y+(a*C(b,3)+b*C(a,3))*z)

def v2(u):
    return (abs(u)&-abs(u)).bit_length()-1

def all_test(quick):
    lines=Path(__file__).resolve().parents[1].joinpath("results","mixed_direct.txt").read_text().splitlines()
    assert len(lines)==37
    cases=set()
    for line in lines:
        r,s,p,b,v=map(int,line.split())
        if not b:
            assert v==standard(r,s)
        else:
            assert r==3*s-1 and v==fixed(s,p,b)
        cases.add((r,s,p,b))
    assert len(cases)==len(lines)
    print('Direct row cycle DP',len(cases),'tests, including two-color signs')
    for s in (3,4):all8(s)
    count=0
    for s in range(2,(19 if quick else 65)+1):
        for r in range(2*s,4*s+2):
            c=standard(r,s)
            assert (c==0)==(s%2 and r==3*s-1)
            if c:
                assert v2(c)==v2(F(2*s-1))+(v2(r-3*s+1) if s%2 else 0)
            count+=1
    print('Exact orders at 2',count)
    for s in range(3,14 if quick else 80,2):
        assert formula(s)==vals(s)
        if s<=11:print('s',s,'A, B, C',*vals(s))
        if s==3: continue
        d=(3*s-1)//2
        a=(d-1)//2
        b=d-1-a
        assert max(a,b)<=s-2
        for p in (0,1):
            for j in range(max(0,s-p-a),min(s-p,b)+1):
                v=fixed(s,p,j)
                assert v and v.denominator==1
    print('Two-color expansion through',s,'axes')
    print('PASS')
if __name__=="__main__":all_test("--quick" in sys.argv)