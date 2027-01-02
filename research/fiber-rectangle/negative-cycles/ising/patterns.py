"""Generate connected simple Eulerian graphs by adding cycles.

Each output record gives the degree, original order, number of retained
vertices, number of paths, and triples (i,j,length). Internal vertices of
the paths are all distinct. A cycle alone has one retained vertex.
"""
from collections import defaultdict,Counter
from functools import cache
from itertools import combinations,permutations,product
from pathlib import Path


def edge(u,v):
    return (u,v) if u<v else (v,u)


def paths(n,edges):
    adj=[[] for _ in range(n)]
    for u,v in edges:
        adj[u].append(v)
        adj[v].append(u)
    assert all(len(a)>=2 and len(a)%2==0 for a in adj)
    core=[i for i,a in enumerate(adj) if len(a)>2]
    if not core:
        return ((0,0,n),)
    c=set(core)
    seen=set()
    raw=[]
    for u in core:
        for v in adj[u]:
            if edge(u,v) in seen:
                continue
            i,j=u,v
            seen.add(edge(i,j))
            t=1
            while j not in c:
                a,b=adj[j]
                i,j=j,a if b==i else b
                e=edge(i,j)
                assert e not in seen
                seen.add(e)
                t+=1
            raw.append((*edge(u,j),t))
    assert len(seen)==len(edges)
    # Only permutations within the same incident-length type can be needed.
    groups=defaultdict(list)
    for x in core:
        loops=tuple(sorted(t for i,j,t in raw if i==j==x))
        star=tuple(sorted(t for i,j,t in raw if i!=j and x in (i,j)))
        groups[-len(adj[x]),loops,star].append(x)
    best=None
    for blocks in product(*(permutations(groups[k]) for k in sorted(groups))):
        relabel={x:j for j,x in enumerate(v for b in blocks for v in b)}
        key=tuple(sorted((*edge(relabel[i],relabel[j]),t) for i,j,t in raw))
        if best is None or key<best:
            best=key
    return best


@cache
def splits(t,r):
    if r==1:
        return ((t,),)
    return tuple((i,)+p for i in range(1,t-r+2) for p in splits(t-i,r-1))


def add_cycle(n,E,j):
    # Choose old vertices on this cycle in cyclic order and then locate
    # the internal new vertices by a composition into positive lengths.
    for r in range(1,min(j,n)+1):
        for subset in combinations(range(n),r):
            for tail in permutations(subset[1:]):
                if r>=3 and tail[0]>tail[-1]:
                    continue
                P=(subset[0],)+tail+(subset[0],)
                pairs=tuple(zip(P,P[1:]))
                forbidden=[i for i,(a,b) in enumerate(pairs) if edge(a,b) in E]
                if len(forbidden)>j-r:
                    continue
                for lengths in splits(j,r):
                    if r==2 and lengths[0]>lengths[1]:
                        continue
                    if any(lengths[i]==1 for i in forbidden):
                        continue
                    ne=set(E)
                    v=n
                    for (a,b),l in zip(pairs,lengths):
                        for _ in range(l-1):
                            ne.add(edge(a,v))
                            a=v
                            v+=1
                        ne.add(edge(a,b))
                    assert len(ne)==len(E)+j
                    yield v,frozenset(ne)


def expand(code):
    v=1+max(j for i,j,k in code)
    E=set()
    for i,j,k in code:
        for _ in range(k-1):
            E.add(edge(i,v))
            i=v
            v+=1
        E.add(edge(i,j))
    assert len(E)==sum(k for i,j,k in code)
    return v,frozenset(E)


def generate(limit):
    reg=defaultdict(dict)
    for d in range(3,limit+1):
        cyc=((0,0,d),)
        reg[d][cyc]=expand(cyc)
        for old in range(3,d-2):
            for n,E in reg[old].values():
                for v,F in add_cycle(n,E,d-old):
                    key=paths(v,F)
                    reg[d].setdefault(key,(v,F))
        keys=sorted(reg[d],key=lambda k:(max(j for i,j,l in k),len(k),k))
        print("degree",d,"types",len(keys),"by retained vertices",
              sorted(Counter(1+max(j for i,j,t in k) for k in keys).items()),flush=True)
        for key in keys:
            n,edges=expand(key)
            assert n==reg[d][key][0] and paths(n,edges)==key
            b=1+max(j for i,j,t in key)
            yield " ".join(map(str,[d,n,b,len(key),*(x for triple in key for x in triple)]))


def records(limit):
    return "\n".join(generate(limit))+"\n"


if __name__=="__main__":
    import sys
    d=int(sys.argv[1]) if len(sys.argv)>1 else 13
    data=records(d)
    target=Path(__file__).with_name("patterns.dat")
    if "--write" in sys.argv:
        target.write_text(data,encoding="ascii",newline="\n")
    else:
        assert target.read_text(encoding="ascii")==data
    print("records",len(data.splitlines()))
    print("PASS")
