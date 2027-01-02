"""Independent check of the most difficult example for each n in 8..13.

This file uses no pattern reader or C++ code. Generate connected simple even
graphs by restricted growth words for Euler tours. Contract factors by
eliminating one variable at a time on the original graph with integer weights.
"""
from collections import defaultdict
from functools import cache
from tails import cycles, scalar, matrix


def canon(edges):
    """Full adjacency code by individualizing unresolved vertex cells."""
    n=1+max(max(a,b) for a,b in edges)
    adj=[set() for _ in range(n)]
    for i,j in edges:
        adj[i].add(j)
        adj[j].add(i)
    if all(len(A)==2 for A in adj):
        return ("cycle",n)

    def refine(cells):
        while True:
            out=[]
            for cell in cells:
                if len(cell)==1:
                    out.append(cell)
                    continue
                parts=defaultdict(set)
                for i in cell:
                    parts[tuple(len(adj[i]&c) for c in cells)].add(i)
                out.extend(parts[k] for k in sorted(parts))
            if len(out)==len(cells):
                break
            cells=out
        if len(cells)==n:
            order=[next(iter(c)) for c in cells]
            return tuple(sum(1<<j for j,v in enumerate(order) if v in adj[u]) for u in order)
        j=min((i for i,c in enumerate(cells) if len(c)>1),key=lambda i:len(cells[i]))
        return min(refine(cells[:j]+[{x},cells[j]-{x}]+cells[j+1:]) for x in cells[j])
    return ("graph",refine([set(range(n))]))


def tours(d):
    edges=set()
    def visit(x,max_seen):
        if len(edges)==d-1:
            if x and (0,x) not in edges:
                yield tuple(sorted(edges|{(0,x)}))
            return
        for y in range(max_seen+2):
            e=(min(x,y),max(x,y))
            if x==y or e in edges:
                continue
            edges.add(e)
            yield from visit(y,max(y,max_seen))
            edges.remove(e)
    yield from visit(0,0)


def eliminate(v,factors,n):
    touched=[(key,f) for key,f in factors if v in key]
    left=[(key,f) for key,f in factors if v not in key]
    rest=tuple(sorted({u for key,_ in touched for u in key}-{v}))
    order=(v,)+rest
    rules=[(tuple(order.index(u) for u in key),f) for key,f in touched]
    @cache
    def new(*values):
        out=0
        for h in range(n):
            x=(h,)+values
            z=1
            for positions,f in rules:
                z*=f(*(x[i] for i in positions))
                if z==0:
                    break
            out+=z
        return out
    return left+[(rest,new)]


def hom(s,E):
    def bond(i,j):
        return s[i][j]
    fac=[(e,bond) for e in E]
    vertices={v for e in E for v in e}
    while vertices:
        def score(v):
            return len({u for key,_ in fac if v in key for u in key}),v
        v=min(vertices,key=score)
        fac=eliminate(v,fac,len(s))
        vertices.remove(v)
    assert len(fac)==1 and fac[0][0]==()
    return fac[0][1]()


def graph(n,z,top=0):
    E=[]
    for u in range(2,n):
        for v in range(1,u):
            if u==12:
                neg=(top>>v)&1
            else:
                neg=z%2
                z//=2
            if neg:
                E.append((v,u))
    assert z==0
    return n,E


def main():
    # The last nonempty degree row at each order in separation.txt.
    inputs=(
        (8,7,(1968255,),(201927,)),
        (9,7,(23162439,),(10564807,)),
        (10,9,(34805420231,),(445681863,)),
        (11,11,(19976998302919,),(19934048629959,)),
        (12,11,(24367562483774663,),(18738019999888583,)),
        (13,12,(24391573580592327,2988),(32308087027348679,2538)))
    shapes={}
    for j in range(3,13):
        h={}
        nwords=0
        for E in tours(j):
            nwords+=1
            h.setdefault(canon(E),E)
        shapes[j]=list(h.values())
        print("degree",j,"Euler words",nwords,"types",len(h),flush=True)
    assert [len(t) for t in shapes.values()]==[1,1,1,2,3,5,9,19,37,86]
    for n,d,u,v in inputs:
        X=graph(n,*u)
        Y=graph(n,*v)
        b=cycles(X)
        assert b==cycles(Y) and scalar(X)!=scalar(Y)
        A,B=matrix(X),matrix(Y)
        checked=0
        for j in range(3,d+1):
            hits=0
            for E in shapes[j]:
                if max(max(e) for e in E)>=n:
                    continue
                x=hom(A,E)
                y=hom(B,E)
                if x!=y:
                    hits+=1
                    assert j==d
                checked+=1
            if j==d:
                assert hits>0
        print("n",n,"b",b,"tested",checked,"first",d,"distinguishing types there",hits,
              "scalar difference",scalar(X)-scalar(Y),flush=True)
    print("PASS")


if __name__=="__main__":
    assert __debug__
    main()
