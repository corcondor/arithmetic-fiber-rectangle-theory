"""Exact certificates for the first invariant degree of the two trees.

Use the sorted rooted-tree words from all possible roots. The minimum
word classifies an unrooted component, and a sorted tuple classifies a
forest without isolated vertices. The ambient n supplies the isolates.
"""
from collections import Counter, defaultdict
from itertools import combinations, permutations
from spin import tree_pair, clique, ij, coeff, bouquet, ring, energy


def forest_code(edges):
    adj=defaultdict(set)
    for u,v in edges:
        adj[u].add(v); adj[v].add(u)
    def key(u,parent):
        return '('+''.join(sorted(key(v,u) for v in adj[u] if v!=parent))+')'
    ans=[]
    seen=set()
    for x in sorted(adj):
        if x in seen: continue
        stack=[x];seen.add(x);part=set()
        while stack:
            v=stack.pop();part.add(v)
            for w in adj[v]:
                if w not in seen:
                    stack.append(w);seen.add(w)
        ans.append(min(key(u,-1) for u in part))
    return tuple(sorted(ans))


def census(edges):
    counts=Counter()
    paths=Counter()
    seen=0
    for k in range(len(edges)+1):
        for subset in combinations(edges,k):
            deg=Counter(x for e in subset for x in e)
            odd=sum(t%2 for t in deg.values())
            name=forest_code(subset)
            counts[k+odd//2,name]+=1
            if max(deg.values(),default=0)<=2:
                paths[k,len(name)]+=1
            seen+=1
    assert seen==2048
    return counts,paths


def arms(lengths,star):
    edges=[]
    idx=1
    for d in lengths:
        if star:
            u=0
        else:
            u=idx
            idx+=1
        for _ in range(d):
            edges.append((u,idx))
            u=idx
            idx+=1
    return edges


def check_cost():
    (A,pa),(B,pb)=[census(tree) for tree in tree_pair()]
    assert pa==pb and len(pa)==28
    print("forests: 2048 subsets per tree, 28 common path-forest bins incl. empty")
    B.subtract(A)
    diff={f:d for f,d in B.items() if d and f[0]<=8}
    count=0
    expected={}
    for star,lengths,delta in [(True,(4,1,1),-2),(True,(3,2,1),4),
                               (True,(2,2,2),-2),(False,(4,2),4),(False,(3,3),-4)]:
        code=forest_code(arms(lengths,star))
        print("cost 8", "arms" if star else "paths",lengths,
              "A",A[8,code],"B",A[8,code]+B[8,code],"B-A",B[8,code])
        expected[8,code]=delta
        count+=1
    assert count==5 and diff==expected
    print("all other forest shapes of cost at most 8 agree")


def components(F):
    adj=defaultdict(list)
    for u,v in F:
        adj[u].append(v)
        adj[v].append(u)
    result=[]
    visited=set()
    for start in sorted(adj):
        if start in visited:
            continue
        stack=[start]
        visited.add(start)
        part=set()
        while stack:
            v=stack.pop()
            part.add(v)
            for w in adj[v]:
                if w not in visited:
                    stack.append(w)
                    visited.add(w)
        assert all(len(adj[u]) in (2,4) for u in part)
        centers=[u for u in part if len(adj[u])==4]
        if not centers:
            result.append(len(part))
        else:
            assert len(centers)==1
            c=centers[0]
            sizes=[]
            for u in adj[c]:
                if u not in part:
                    continue
                prev=c
                d=1
                while u!=c:
                    part.remove(u)
                    a,b=adj[u]
                    prev,u=u,b if a==prev else a
                    d+=1
                sizes.append(d)
            assert len(sizes)==2
            return ("joined",*sorted(sizes))
    return ("separate",*sorted(result))


def check_completions():
    tally=Counter()
    for star,lengths,delta in [(True,(4,1,1),-2),(True,(3,2,1),4),
                               (True,(2,2,2),-2),(False,(4,2),4),(False,(3,3),-4)]:
        es=arms(lengths,star)
        deg=Counter(u for e in es for u in e)
        odd=sorted(i for i,k in deg.items() if k%2)
        assert len(odd)==4
        for b in odd[1:]:
            pair=[(odd[0],b),tuple(x for x in odd if x not in (odd[0],b))]
            if not set(es).intersection(pair):
                tally[components(es+pair)]+=(-2)**6*delta
    tally={k:v for k,v in tally.items() if v}
    print("degree 8 Walsh orbit differences",sorted(tally.items()))
    assert tally=={("joined",3,5):-256,("joined",4,4):256,
                   ("separate",3,5):256,("separate",4,4):-256}
    d=0
    for (style,a,b),x in tally.items():
        e=bouquet(a,b) if style=="joined" else ring(a)+ring(b,a)
        d+=x*coeff(e)
    print("energy difference at order 8 via orbit sums",d)
    assert d==-288


def local_counts(n,edge):
    lists=[]
    for j in (3,4,5):
        val=[0]*n
        for S in combinations(range(n),j):
            b=0
            for P in permutations(S[1:]):
                if P[0]>=P[-1]:
                    continue
                z=1
                seq=(S[0],)+P+(S[0],)
                for v,w in zip(seq,seq[1:]):
                    z*=edge[ij(v,w)]
                b+=z<0
            for v in S:
                val[v]+=b
        lists.append(val)
    a,b,c=lists
    return sum(i*i for i in a),sum(i*i for i in b),sum(i*j for i,j in zip(a,c))


def direct():
    for n,H in [(12,[]),(13,[]),(15,[(12,13),(13,14),(14,12)]),
                (16,[(12,15),(12,14),(13,14),(13,15),(14,15)])]:
        signs=[clique(n,H+es) for es in tree_pair()]
        stats=[local_counts(n,s) for s in signs]
        a,b=stats
        assert tuple(y-x for x,y in zip(a,b))==(0,128,-64)
        c,d=[energy(n,s,8) for s in signs]
        assert c[:8]==d[:8] and d[8]-c[8]==-288
        print("n",n,"background edges",len(H),"A,B (T,U,V)",stats,"E8 difference",d[8]-c[8])
    # Check the purely graph-theoretic readout for two replacements in one graph.
    A,B=tree_pair()
    points=[]
    for T,S in ((A,A),(A,B),(B,B)):
        points.append(local_counts(24,clique(24,T+[(u+12,v+12) for u,v in S])))
    assert all(tuple(y-x for x,y in zip(a,b))==(0,128,-64)
               for a,b in zip(points,points[1:]))
    print("n 24 disjoint AA, AB, BB",points)


if __name__=="__main__":
    assert __debug__
    check_cost()
    check_completions()
    direct()
    print("PASS")
