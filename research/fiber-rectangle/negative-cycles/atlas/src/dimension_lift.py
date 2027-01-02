"""Tests of dimension lifting and the construction with two paths per edge.

Run with python dimension_lift.py and assertions on.
All direct tests use the simple graph and the general algorithm in dimension_two.
No graph library is needed. The auxiliary graph has labeled parts 1..p, 1..q.
"""
from collections import Counter
from itertools import product, combinations
from math import prod
from fractions import Fraction
from dimension_two import Graph, ring_formula
if not __debug__:
    raise RuntimeError("Keep assertions enabled.")


def lifted(p,q,d,markers):
    lengths=[2+2*i for i in range(1,markers+1)]
    sizes=[p,q]+[3]*d+[1,1]+[3]*markers
    t=len(sizes)
    G=Graph(t)
    for i,(size,length) in enumerate(zip(sizes,[2]*(t-markers)+lengths)):
        for _ in range(size):
            G.path(i,(i+1)%t,length)
    return G


def incidence(p,q,edges,extra=0):
    assert len(edges)==len(set(edges))>=3 and p>=1 and q>=1
    assert all(1<=i<=p and 1<=j<=q for i,j in edges)
    # If there are only a few edges, allow a longer connecting path.
    assert extra>=0
    G=Graph(2*len(edges))
    for k,(i,j) in enumerate(edges):
        u=2*k
        for sign in (-1,1):
            G.path(u,u+1,q+1+i+sign*j)
        G.path(u+1,(u+2)%(2*len(edges)),1+(extra if k==0 else 0))
    return G


def degree_hist(p,q,edges):
    counts=Counter()
    forests=0
    for mask in range(1<<len(edges)):
        deg=[0]*(p+q)
        parent=list(range(p+q))
        def root(u):
            while u!=parent[u]:
                u=parent[u]
            return u
        tree=True
        for k,(i,j) in enumerate(edges):
            if (mask>>k)&1:
                u,v=i-1,p+j-1
                deg[u]+=1
                deg[v]+=1
                a,b=root(u),root(v)
                if a==b:tree=False
                parent[a]=b
        counts[tuple(deg)]+=1
        forests+=tree
    assert forests==len(counts)
    return counts


def verify(p,q,edges,extra=0):
    G=incidence(p,q,edges,extra)
    shortest=sum(q+1+i-j+1 for i,j in edges)+extra
    assert shortest%2==0 and shortest>2*(q+1+p)
    locals_=sorted(set(2*(q+1+i) for i,j in edges))
    long=Counter({shortest:1})
    for _,j in edges:
        long.update({k+2*j:v for k,v in long.items()})
    totals=Counter(2*(q+1+i) for i,j in edges)+long
    L,C,H=G.direct(dimension=len(totals))
    assert dict(zip(L,C))==totals
    assert max(map(len,G.adj))==3
    assert len(G.edges)-len(G.adj)==len(edges)
    assert sum(H.values())==2**(1+len(edges))
    marg=degree_hist(p,q,edges)
    by_degree=Counter()
    for deg,h in marg.items():
        vals=[deg[k//2-q-2] for k in locals_]
        poly=Counter({shortest:1})
        for j in range(1,q+1):
            total=sum(y==j for x,y in edges)
            for u in range(total):
                sign=-1 if u<deg[p+j-1] else 1
                poly.update({k+2*j:sign*v for k,v in poly.items()})
        for sign in (1,-1):
            v=tuple(vals+[(long[k]-sign*poly[k])//2 for k in sorted(long)])
            assert v not in by_degree
            by_degree[v]=h
    assert H==by_degree and len(H)==2*len(marg)
    return (len(G.adj),len(G.edges),tuple(L),C),H


def parts_to_edges(parts):
    edges=[]
    start=1
    for a in parts:
        assert a>=2
        for i in range(a):
            edges.extend([(start+i,start+i),(start+i,start+(i+1)%a)])
        start+=a
    return edges


def regular_tests():
    print("auxiliary cycle half-lengths, n, m, k, I, V, M, ratio")
    signatures={}
    for parts in ((2,),(3,),(2,2),(4,),(2,3),(5,),(3,3),(2,4),(2,2,2),(6,)):
        t=sum(parts)
        shape,hist=verify(t,t,parts_to_edges(parts))
        n,m,L,C=shape
        assert n==6*t*(t+1) and m==n+2*t and len(L)==(t+1)**2
        assert shape==signatures.setdefault(t,shape)
        I,V,M=sum(hist.values()),len(hist),max(hist.values())
        assert I==2**(2*t+1)
        assert V==2*prod(4**j-1 for j in parts)
        assert M==2**len(parts)
        assert sum(x==1 for x in hist.values())==2*prod(4**j-2 for j in parts)
        assert sum(x*x for x in hist.values())==2*prod(4**j+2 for j in parts)
        print(parts,n,m,len(L),I,V,M,Fraction(V,I),flush=True)


def examples():
    # Acyclic, overlapping cycles and unequal degrees in the auxiliary graph.
    for p,q,edges in [(3,3,[(1,1),(1,2),(2,2),(2,3),(3,3)]),
                      (2,3,list(product((1,2),(1,2,3)))),
                      (3,3,list(product((1,2,3),repeat=2))),
                      (3,3,list(product((1,2,3),repeat=2))[1:-1])]:
        shape,hist=verify(p,q,edges,sum(q+2+i-j for i,j in edges)%2)
        print("other",p,q,len(edges),len(shape[2]),sum(hist.values()),
              len(hist),max(hist.values()),flush=True)
    for t in range(3,10):
        count=0
        for edges in combinations(list(product((1,2,3),repeat=2)),t):
            degree_hist(3,3,edges)
            count+=1
        print("forest equality",t,count)


def marker_tests():
    print("signs p q d t, dimension I V maximum")
    for p,q,d,t in [(7,5,0,1),(7,5,0,2),(7,5,1,1)]:
        G=lifted(p,q,d,t)
        a,b,_,_=ring_formula(p,q,d)
        L,C,H=G.direct(dimension=2+t)
        assert (sum(H.values()),len(H))==(a*2**t,b*2**t)
        print(p,q,d,t,len(L),sum(H.values()),len(H),max(H.values()),flush=True)


if __name__=="__main__":
    examples()
    regular_tests()
    marker_tests()
    print("PASS")
