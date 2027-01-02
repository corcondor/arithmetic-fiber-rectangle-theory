"""Direct tests for the two-length structure theorem. Python + NetworkX.

The bipartite generator allows interchanging the two sides to produce
duplicate representatives when they are equally large. Coverage is the
point of this test, not the number of graph isomorphism classes.
"""
from collections import Counter, defaultdict
from itertools import combinations, permutations
from math import comb, prod, log2
import networkx as nx
from dimension_two import Graph

if not __debug__:
    raise RuntimeError("Use Python without -O")


def binary_matrices(r, cap):
    """All column multisets of weight >=2, modulo row permutations."""
    alphabet = [s for s in range(1 << r) if s.bit_count() >= 2]
    perms = [dict((s, sum(1 << row[j] for j in range(r) if s>>j&1))
                  for s in alphabet) for row in permutations(range(r))]
    current = {()}
    for n in range(1,cap+1):
        # Delete one column, put the remainder in its orbit representative,
        # then append the image of this column. This reaches every orbit.
        nxt = set()
        done = set()
        for a in sorted(current):
            for z in alphabet:
                t = tuple(sorted(a+(z,)))
                if t in done:
                    continue
                nxt.add(t)
                for p in perms:
                    done.add(tuple(sorted(p[y] for y in t)))
        current = nxt
        if n<r:
            continue
        for w in sorted(nxt):
            if min(sum((s>>i)&1 for s in w) for i in range(r))<2:
                continue
            g=nx.Graph()
            g.add_edges_from((i,r+j) for i in range(r)
                             for j,s in enumerate(w) if (s>>i)&1)
            yield g


def all_cycles(G):
    found = []
    lengths = set()
    for s in G:
        stack = [(s,)]
        while stack:
            path = stack.pop()
            for x in G[path[-1]]:
                if x==s and len(path)>=3 and path[1]<path[-1]:
                    found.append(path)
                    lengths.add(len(path))
                    if len(lengths)>2:
                        return [],set()
                elif x>s and x not in path:
                    stack.append(path+(x,))
    return found,lengths


def chain_edges(p):
    return {frozenset((x,y)) for x,y in zip(p,p[1:])}


def ears(G,V,E):
    for a in V:
        stack=[(a,)]
        while stack:
            p=stack.pop()
            for x in G[p[-1]]:
                if x in p or frozenset((p[-1],x)) in E:
                    continue
                if x not in V:
                    stack.append(p+(x,))
                elif a<x:
                    yield p+(x,)


def group_size(paths):
    return Counter(paths)


def pair_stat(p):
    groups=Counter((k.bit_length(),k%2) for k in p)
    return sum(v//2 for v in groups.values())


def check(G,C,short,rank,cycles):
    b=len(C)
    V=set(C)
    E=chain_edges(C+(C[0],))
    D=max(dict(G.degree()).values())
    nlong=sum(len(c)==b for c in cycles)
    nshort=len(cycles)-nlong
    # Greedily add external diameters to two halves of C.
    extra=[]
    while True:
        q=next((q for q in ears(G,V,E) if 2*(len(q)-1)==b),None)
        if q is None:
            break
        x,y=q[0],q[-1]
        assert x in C and y in C and 2*abs(C.index(x)-C.index(y))==b
        if extra:
            assert (x,y)==(extra[0][0],extra[0][-1])
        extra.append(q)
        V.update(q)
        E.update(chain_edges(q))
    m=2+len(extra)
    assert m<=D
    rem=list(ears(G,V,E))
    assert all(2*(len(q)-1)<=short for q in rem)
    if m==2 and b<=2*short:
        attached=set(p[i] for p in rem for i in [0,-1])
        residual=G.subgraph(set(G)-V)
        assert len(attached)<=64 and (not residual or nx.is_forest(residual))
        assert rank<=1+64*D
        return "short regime"
    if m==2:
        arms=[C+(C[0],)]
    else:
        i=C.index(x)
        turn=C[i:]+C[:i]
        arms=[turn[:b//2+1],(x,)+turn[:b//2-1:-1]]+extra
        assert all(p[0]==x and p[-1]==y for p in arms)
    spans=[Counter() for p in arms]
    special=0
    for q in rem:
        assert not set(q[1:-1])&V and not chain_edges(q)&E
        V.update(q)
        E.update(chain_edges(q))
        a,z=q[0],q[-1]
        d=len(q)-1
        if m>=3 and (a,z)==(x,y):
            assert 2*d==2*short-b
            special+=1
            continue
        assert 2*d==short
        options=[]
        for j,p in enumerate(arms):
            if a in p and z in p:
                if m==2:
                    span=next(frozenset(((u+t)%b for t in range(d))) for u,v
                              in [(p.index(a),p.index(z)),(p.index(z),p.index(a))]
                              if (u+d)%b==v)
                else:
                    left,right=sorted((p.index(a),p.index(z)))
                    assert right-left==d
                    span=frozenset(range(left,right))
                options.append((j,span))
        (j,span),=options
        assert all(span==s or not s&span for s in spans[j])
        spans[j][span]+=1
    assert special<=1 and V==set(G) and len(E)==G.number_of_edges()
    assert rank==m+special-1+sum(sum(c.values()) for c in spans)
    arrays=[[w+1 for w in c.values()] for c in spans]
    P=[prod(p) for p in arrays]
    if m==2:
        assert nlong==P[0]
    else:
        assert nlong==sum(x*y for x,y in combinations(P,2))
    assert nshort==special*sum(P)+sum(comb(k,2) for p in arrays for k in p)
    for p in arrays:
        z=pair_stat(p)
        assert len(p)<=2*(D.bit_length()-1)+2*z
        assert sum(p)<(8+2*z)*D
    return "ring" if m==2 else ("theta+short" if special else "theta")


def study(graphs,title):
    kinds=Counter()
    counts=Counter()
    totals=[0,0,0]
    peak=0
    for G in graphs:
        if not nx.is_biconnected(G):
            continue
        totals[0]+=1
        cycles,lengths=all_cycles(G)
        if len(lengths)!=2:
            continue
        totals[1]+=1
        rank=G.number_of_edges()-len(G)+1
        peak=max(peak,rank)
        a,b=sorted(lengths)
        counts[a,b]+=1
        for C in cycles:
            if len(C)==b:
                kinds[check(G,C,a,rank,cycles)]+=1
                totals[2]+=1
    print(title, "biconnected, two lengths, longest-cycle choices", *totals,
          "max rank",peak)
    print("spectra",sorted(counts.items()))
    print("cases",sorted(kinds.items()),flush=True)


def make(arms,shortcut=0):
    g=Graph(2)
    for seq in arms:
        u=0
        for j,(copies,length) in enumerate(seq):
            v=1 if j+1==len(seq) else g.vertex()
            for i in range(copies):
                g.path(u,v,length)
            u=v
    if shortcut:
        g.path(0,1,shortcut)
    return g


def samples():
    # Equal-length positions, adjacent bundles, reflected profiles,
    # and a short common arm that is not contained in a longest cycle.
    A=[(2,2),(1,2),(4,2)]
    B=[(1,2),(3,2),(1,2)]
    C=[(1,6)]
    W=[(1,1),(3,2)]
    a=[(3,2),(1,2),(3,2)]
    b=[(1,2),(2,2),(2,2)]
    for arms,shortcut in [([A,B,C],0),([A,A[::-1],C],0),([A,A,C],0),
                           ([a,a,C],0),([b,b,b],0),([A,C],0),([W,W,W],1)]:
        gg=make(arms,shortcut)
        G=nx.Graph()
        G.add_edges_from(gg.edges)
        yield G
        lengths,num,hist=gg.direct()
        print("  sample",len(G),G.number_of_edges(),"D",max(dict(G.degree()).values()),
              "lengths",lengths,"cycles",num,"classes",sum(hist.values()),
              "vectors",len(hist),flush=True)


if __name__=="__main__":
    print("NetworkX",nx.__version__)
    study((g for g in nx.graph_atlas_g() if len(g)>=3),"atlas through 7")
    for r in range(2,6):
        study(binary_matrices(r,11-r),f"bipartite rows {r}, up to 11 vertices")
    study(samples(),"specified cases")
    print("PASS")
