"""Mixed differences from a graph with four paths. No traversal of K_(2q+1).
Uses the restriction counts of edge configurations, and an independent
coefficient calculation that enumerates row paths on all labelled endpoints."""
from collections import Counter
from math import factorial as F, comb
from operator import xor
from functools import reduce
from matchings import match
from rectangles import injections
import sys
if not __debug__:raise RuntimeError("Keep assertions enabled.")

def trade(lengths,side):
    # Indicator of parity zero (one) takes even (odd) numbers of entire paths.
    d=sum(lengths)
    a=[tuple(lengths[i] for i in range(4) if mask>>i&1)
       for mask in range(1,16) if mask.bit_count()%2==side]
    return a+([(d,),(d,)] if side else [(1,d-1),(1,d-1)])

def profile(paths):
    # A proper part of a path contributes individual edges in no cycle.
    # With two complete paths we keep the total cycle length.
    # With three or more paths retain all the parallel-path lengths.
    t=len(paths)
    res=Counter()
    for mask in range(1<<t):
        used=[paths[i] for i in range(t) if mask>>i&1]
        m=sum(used)
        part=() if len(used)<2 else ((m,) if len(used)==2 else tuple(sorted(used)),)
        ways=[1]
        for i,a in enumerate(paths):
            if mask>>i&1:continue
            h=[0]*(len(ways)+a-1)
            for j,x in enumerate(ways):
                for l in range(a):h[j+l]+=x*comb(a,l)
            ways=h
        for j,x in enumerate(ways):res[(m+j,part)]+=x
    assert sum(res.values())==1<<sum(paths)
    return res

def multiply(A,B,d):
    C=Counter()
    for (i,x),u in A.items():
        for (j,y),v in B.items():
            if i+j<=d:C[(i+j,tuple(sorted(x+y)))]+=u*v
    return C

def zero(z):
    # Among the profile representatives a full support has zero
    # incidence sum exactly if there are no single free edges and
    # every component is a cycle or has an even number of paths.
    r,u=z
    return r==sum(sum(x) for x in u) and all(len(x)==1 or len(x)%2==0 for x in u)

def check_profile(lengths):
    d=sum(lengths)
    now=[]
    for side in (0,1):
        pathsets=trade(lengths,side)
        assert sum(sum(p) for p in pathsets)==6*d
        assert sum(sum(p)-len(p)+1 for p in pathsets)==6*d-11+3*side
        v=Counter({(0,()):1})
        for p in pathsets:v=multiply(v,profile(p),d)
        for h in range(d+1):assert sum(n for (j,x),n in v.items() if j==h)==comb(6*d,h)
        now.append(v)
    now[0].subtract(now[1])
    diff={a:b for a,b in now[0].items() if b}
    assert all(k[0]==d for k in diff)
    E=Counter({(d,(tuple(sorted(lengths)),)):1,(d,((d,),)):2})
    for i in range(1,4):
        t=lengths[i]+lengths[0]
        E[d,tuple(sorted(((t,),(d-t,))))]-=1
    assert {k:c for k,c in diff.items() if zero(k)}==dict(E)
    assert not sum(E.values())
    return E

def paths_labels(pathsets):
    # Binary vertex-edge incidence, with one vertex per component omitted.
    z=[]
    bit=1
    for a in pathsets:
        terminal=bit;bit<<=1
        for l in a:
            h=0
            for i in range(l-1):
                z.append(h^bit)
                h=bit;bit<<=1
            z.append(h^terminal)
    assert len(z)==len(set(z)) and min(z)>0
    return tuple(z)

def direct(q,labels):
    # For exactly 2k specified nonzero endpoints the next three lengths
    # allow 0..2 more rows or columns. One internal auxiliary column
    # consumes one extra row. Orthogonality sums its free label to zero.
    d=len(labels)
    k=d//2
    free=q+1-d
    base=plus=pair=via=bridge=0
    def I(a):return injections(q,tuple(sorted(a)))
    for num,m in enumerate(match(labels)):
        if num%125==0:injections.cache_clear()
        h=tuple(x^y for x,y in m)
        base+=I(h)
        for i,(x,y) in enumerate(m):
            v=h[:i]+h[i+1:]
            g=I(v+(x,y))
            plus+=g
            via+=g*(q-k-1)
            # add a second zero and remove all occupied physical columns
            bridge+=g-sum(I(v+(x^a,y^a)) for a in labels)
            for j in range(i+1,k):
                a,b=m[j]
                pair+=I(h[:i]+h[i+1:j]+h[j+1:]+(x,y,a,b))
    scale=2**(k-1)*F(k-1)
    return (scale*base,scale*(base*k*free+plus),
            scale*(base*comb(k+1,2)*free*(free-1)+plus*k*free+pair+via+bridge))

def check(k,do):
    d=2*k
    a,b,c=3,3,d-7
    lengths=(1,a,b,c)
    E=check_profile(lengths)
    q=1<<(6*d-8)
    want=3*(-1)**(k-2)*4**k*F(k-1)*F(a)*F(b)*F(c)*q**3
    if do:
        z=[0,0,0]
        for (_,u),weight in E.items():
            x=paths_labels([t if len(t)>1 else (1,t[0]-1) for t in u])
            assert len(x)==d and not reduce(xor,x)
            y=direct(q,x)
            for i,v in enumerate(y):z[i]-=(1<<(d-1))*weight*v  # negative cycle count = (total - signed sum)/2
            print('k',k,'components',u,'weight',weight,'coefficient',*y,flush=True)
        assert z==[0,0,want],(z,want)
    print('length',3*k+2,'dimension',6*d-8,'b difference divided by q^3',want//q**3,'direct' if do else 'profile',flush=True)
if __name__=='__main__':
    for k in range(5,9 if '--quick' in sys.argv else 14):
        check(k,'--quick' not in sys.argv and k<=(6 if '--extended' in sys.argv else 5))
    print('PASS')