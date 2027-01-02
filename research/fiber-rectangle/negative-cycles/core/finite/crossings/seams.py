"""Check local compatibility at the join of two disks (splitting.md §6).

By default use the sample list of pairs.py. With --stdin read plantri
ASCII rotations, one per line. All calculations use the original
triangulations without assuming the paired-state existence theorem.
"""
from collections import Counter
from itertools import product
import sys
from pairs import sphere, SAMPLES, rings
from caps import sides


def opposite(g,b,d,z,t,x):
    """Pole tree and two joint trees after deleting the edge bd."""
    n = len(g)
    order = [b,d,z,t,x]
    while len(order)<n:
        order.append(max(set(range(n))-set(order),
                         key=lambda v:(len(g[v].intersection(order)), v)))
    mask = 0

    def visit(i,forest,selected):
        nonlocal mask
        if mask==3:
            return
        if i==n:
            if len(forest)==3 and any(b in s and d in s for bit,s in forest):
                assert not any(z in s and t in s for bit,s in forest)
                mask |= 1<<selected
            return
        j = order[i]
        for bit in (0,1):
            if i==4 and (mask>>bit)&1:
                continue
            keep, merged = [], {j}
            for c,part in forest:
                k = len(g[j]&part) if c==bit else 0
                if k==0:
                    keep.append((c,part))
                elif k==1:
                    merged.update(part)
                else:
                    break
            else:
                if z in merged and t in merged:
                    continue
                visit(i+1,keep+[(bit,merged)],bit if i==4 else selected)

    # b and d separate at this point as bd has been removed.
    visit(4,[(1,{b}),(1,{d}),(0,{z}),(0,{t})],None)
    return mask


def types(model):
    n,_,edges,_ = model
    g = [set() for _ in range(n)]
    for i,j in edges:
        g[i].add(j)
        g[j].add(i)
    s = sides(n,g)
    for edge in edges:
        for b in edge:
            d, = edge-{b}
            cs = g[b]&g[d]
            for z in cs:
                t, = cs-{z}
                x, = (g[b]&g[z])-{d}
                A = [0,0]
                for u in s:
                    if u[b] and not u[d] and not u[z]:
                        A[u[t]] |= 1<<u[x]
                O = opposite(g,b,d,z,t,x)
                assert min(A)>0 and (A[0]|A[1])==3 and O>0
                triple = (*A,O)
                if len(g[b])==4:
                    assert triple==(2,1,2)
                yield triple


def compatible(a,b):
    return (3 in (a[2],b[2]) or any(x==y==3 for x,y in zip(a[:2],b[:2]))
            or max(a[:2]+b[:2])<3)


if __name__=="__main__":
    if len(sys.argv)==1:
        models = [sphere(row) for _,row,_ in SAMPLES]+[rings(k)[0] for k in range(2,5)]
    else:
        assert sys.argv[1:]==['--stdin']
        models = (sphere(line) for line in sys.stdin if line.strip())
    count = Counter()
    for model in models:
        count.update(types(model))
    assert count and all(compatible(a,b) for a,b in product(count, repeat=2))
    print("Masks 1,2,3 mean {0}, {1}, {0,1}")
    for a,n in sorted(count.items()):
        print(*a,n)
    print("PASS",sum(count.values()),"markings,",len(count)**2,"pairs of types")
