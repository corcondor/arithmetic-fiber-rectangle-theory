"""Independent checks of proximity.cpp.  Python 3.10+ stdlib, no compiler needed.

For 8 and 9 vertices, (i) flip every single edge and pair of edges, and
(ii) normalize the graph at the first surviving vertex, then match by
triangle isomorphisms. Read the aggregates for larger sizes. The C++
exhaustive run uses only the list of nontrivial fibres in results/.
"""
from collections import Counter
from itertools import combinations
import sys
from math import comb
from ports import signs
from nine import isomorphic
from certificate import load,summary
from cover import direct

if not __debug__:
    raise RuntimeError("Run without -O")

def decode(n,g):
    v = int(g)
    return {(i,j) for j in range(2,n) for i in range(1,j) if
            v>>(comb(j-1,2)+i-1)&1}

def triangle_data(A):
    return [(i,j,k) for i,j,k in combinations(range(len(A)),3)
            if A[i][j]*A[j][k]*A[k][i]<0]

def close(n,X,Y):
    # Necessary test on the number of negative triangles is recomputed
    # from the list of triples. All surviving signs are checked exactly.
    B = signs(n,Y)
    b = len(triangle_data(B))
    E = list(combinations(range(n),2))
    flags=set()
    for s in (1,2):
        for Z in combinations(E,s):
            G = signs(n,X.symmetric_difference(Z))
            if len(triangle_data(G))==b and isomorphic(G,B):
                flags.add((s,len(set(sum(Z,())))))
    return flags

def cards(A,B):
    n=len(A)
    scores = {7}
    def sub(G,i):
        z = [j for j in range(n) if j!=i]
        return [[G[x][y] for y in z] for x in z], [G[i][y] for y in z]
    def fix(G,b,x):
        order = [x]+[k for k in range(n-1) if k!=x]
        s = [G[x][k] if k!=x else 1 for k in order]
        return ([[G[i][j]*u*v for i,u in zip(order,s)] for j,v in zip(order,s)],
                [b[j]*u for j,u in zip(order,s)])
    for i in range(n):
        G,g = fix(*sub(A,i),0)
        for j in range(n):
            H,h = sub(B,j)
            if not isomorphic(G,H):
                continue
            for root in range(n-1):
                T,t=fix(H,h,root)
                if sorted(map(sum,G))!=sorted(map(sum,T)):
                    continue
                def match(p):
                    if len(p)==n-1:
                        v=sum(x!=t[y] for x,y in zip(g,p))
                        scores.add(min(v,n-1-v))
                        return
                    k=len(p)
                    for x in range(1,n-1):
                        if x not in p and sum(T[x])==sum(G[k]) and all(
                          G[k][u]==T[x][y] for u,y in enumerate(p)):
                            match(p+[x])
                match([0])
    return min(scores)

def small(n,quick):
    hist=Counter()
    classes=Counter()
    count=0
    for line in load("collisions_"+str(n)).splitlines():
        t=line.split()
        v=tuple(map(int,t[2:n]))
        assert t[1]=="NCV" and t[n]=="classes"
        graphs=[decode(n,x) for x in t[n+1:]]
        assert len(graphs)==int(t[0])
        if not quick:
            for e in graphs:
                assert direct(n,e)==v
        best=[7]*len(graphs)
        distance=[3]*len(graphs)
        for i,j in combinations(range(len(graphs)),2):
            X,Y=graphs[i],graphs[j]
            f=close(n,X,Y)
            s=cards(signs(n,X),signs(n,Y))
            assert s>0
            assert (s==1)==((1,2) in f)
            if s>1:
                assert (s==2)==((2,3) in f)
            flags=(s,int((2,4) in f),0)
            hist[flags]+=1
            for k in (i,j):
                best[k]=min(best[k],s)
                distance[k]=min([distance[k]]+[p for p,q in f])
            count+=1
        for s,d in zip(best,distance):
            classes['star',s]+=1
            classes['d',d]+=1
    print("direct flips and normalized vertex-deleted isomorphisms",n,count,dict(hist))
    return hist,classes


def generated():
    result = {}
    rows=iter(load("nine_image").splitlines())
    for n in range(10,14):
        line=next(rows).split()
        assert line[::2]==["n","configurations","H-zero","same","classes","pairs","fixed","overlap"]
        serial,N,Z,S,K,P,F,O=map(int,line[1::2])
        t=n-9
        assert serial==n and N==1<<(6+(t-1)*(t+6)//2)
        assert Z==(N*comb(t,t//2)//(1<<t) if t%2==0 else 0)
        assert O<=F<=S<=Z and O<=K and P<=N-S
        x,y=next(rows).split(" degrees ")
        assert x.split()[0]=="abs-H"
        values=dict(tuple(map(int,item.split(","))) for item in x.split()[1:])
        deg=dict(tuple(map(int,item.split(","))) for item in y.split())
        assert all(0<=h<=t and (t-h)%2==0 for h in values)
        assert sum(values.values())==P and sum(deg.values())==K
        assert sum(i*j for i,j in deg.items())==2*P
        result[n]=(K,P)
    assert not list(rows)
    print("generated pairs by switching isomorphism",result)
    return result

def aggregate(quick):
    rev=generated()
    tested = []
    rows=iter(load("proximity").splitlines())
    for n in range(8,14):
        t=next(rows).split()
        assert t[::2]==["n","groups","classes","pairs"]
        serial,mass,classes,pairs=map(int,t[1::2])
        assert n==serial
        data=(load("census_7_11").splitlines()[n-7] if n<=11 else
              load("census_12" if n==12 else "histogram13"))
        i,v,k,m=summary(data)
        assert mass==v-m[1] and classes==i-m[1] and pairs==sum(comb(a,2)*z for a,z in m.items())
        hist=Counter()
        count=Counter()
        for line in rows:
            a=line.split()
            if a[0]=="classes":
                break
            assert a[::2]==["star","separate","gadget","pairs"]
            d,f,g,p=map(int,a[1::2])
            assert (d==7 or 1<=d<=(n-1)//2) and f in [0,1] and g in [0,1] and p>0
            assert not g or d<=2
            assert not n%2 or d>1
            assert (d,f,g) not in hist
            hist[d,f,g]=p
            count["star",d]+=p
            count["d",min(d,2 if f else 3)]+=p
            count["g"]+=g*p
        assert sum(hist.values())==pairs
        def parse(a,kind,total):
            assert a[0]==kind and a[1:10:2]==["d-1","d-2","d-more","gadget","star"]
            assert len(a)==17
            c=Counter()
            for j in range(1,4):
                c["d",j]=int(a[j*2])
            c["g"]=int(a[8])
            for j in range(1,8):
                c["star",j]=int(a[9+j])
            assert all(sum(c[v,j] for j in range(1,8))==total for v in ["star","d"])
            assert c["d",1]==c["star",1] and c["g"]<=c["star",1]+c["star",2]
            return c
        c=parse(a,"classes",classes)
        assert parse(next(rows).split(),"pairs",pairs)==count
        for label in ('d','star'):
            for j in range(1,8):
                assert sum(c[label,t] for t in range(1,j+1))<=2*sum(count[label,t] for t in range(1,j+1))
        assert c["g"]<=2*count["g"]
        assert min(j for j in range(1,4) if c["d",j])==(1 if n>=10 and n%2==0 else 2)
        if n<=9:
            h0,c0=small(n,quick)
            assert hist==h0 and c==c0
        assert (c["g"],count["g"])==rev.get(n,(0,0))
        tested.append(n)
    assert not list(rows)
    print("census totals, distances and parity",tested)
    print("PASS")

if __name__=="__main__":
    aggregate("--quick" in sys.argv)
