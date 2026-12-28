"""Exact two-colour forest profiles, a false positive if length is ignored,
and a Burnside check on the number of two-coloured graphs.
The keys count vertices used, then runs with endpoint colours 00, 01, 11.
A run with different endpoint colours is oriented from 0 to 1.
"""
from collections import Counter
from itertools import combinations,permutations
from functools import lru_cache
from math import prod, factorial
from burnside import partitions
from cover import direct
if not __debug__:
    raise RuntimeError("Run without -O")

# Negative edges on {0,...,5}. The graph is a triangle with a path of length 3 attached.
edges={(0,2),(1,3),(1,4),(1,5),(2,5),(3,4)}
roots=(3,5)


def signs(n,neg):
    return [[0 if i==j else -1 if (min(i,j),max(i,j)) in neg else 1
             for j in range(n)] for i in range(n)]


def profile(A,col):
    """Exact polynomial of sets of disjoint oriented paths. No hashing."""
    n=len(A)
    types=list(combinations(range(max(col)+2),2))
    types=[(i,j-1) for i,j in types]
    zero=(0,)*(1+len(types))
    @lru_cache(None)
    def paths(mask):
        V=[i for i in range(n) if mask>>i&1]
        a=Counter()
        for p in permutations(V):
            i=col[p[0]]
            j=col[p[-1]]
            if i<=j:
                a[types.index((i,j))]+=prod(A[x][y] for x,y in zip(p,p[1:]))
        return a
    @lru_cache(None)
    def sets(mask):
        if not mask:
            return Counter({zero:1})
        pivot=mask&-mask
        rem=mask^pivot
        z=sets(rem).copy()
        part=rem
        while True:
            use=part|pivot
            for i,x in paths(use).items():
                for k,v in sets(mask^use).items():
                    d=list(k)
                    d[0]+=use.bit_count()
                    d[i+1]+=1
                    z[tuple(d)]+=v*x
            if not part:
                break
            part=(part-1)&rem
        return z
    # Preserve negative coefficients as well as positive ones.
    return {k:v for k,v in sets((1<<n)-1).items() if v}


def gadget(root):
    a=[i for i in range(6) if i!=root]+[root]
    return {(i,j) for i,j in combinations(range(6),2)
            if tuple(sorted((a[i],a[j]))) in edges}


def expand(n,negative,v,x,root):
    """Replace v by five vertices; x remains in the graph. All outputs relabelled."""
    assert v!=x
    G=signs(n,negative)
    ext=[i for i in range(n) if i not in (v,x)]
    A=signs(6,gadget(root))
    for i in range(5):
        A[i][5]*=G[v][x]
        A[5][i]=A[i][5]
    back=[v]*5+[x]+ext
    return {(i,j) for i,j in combinations(range(n+4),2)
            if (A[i][j] if j<6 else G[back[i]][back[j]])<0}


def polynomial(root):
    return profile(signs(6,gadget(root)),[0]*5+[1])



def coloured_count(n):
    from math import gcd
    def types(k):
        for p in partitions(k,k):
            z=1
            for a,m in Counter(p).items():
                z*=a**m*factorial(m)
            yield p,factorial(k)//z
    total=0
    for i in range(1,n//2+1):
        count=0
        for p,x in types(i):
            for q,y in types(n-i):
                t=p+q
                # Orbits of edges inside a permutation cycle and between cycles.
                orbits=sum(a//2 for a in t)+sum(gcd(a,b) for a,b in combinations(t,2))
                count+=x*y*(1<<orbits)
        c,r=divmod(count,factorial(i)*factorial(n-i))
        assert not r
        total+=c
    return total


def decode(n,v):
    return {(i,j) for i,j in combinations(range(n),2) if v>>(j*(j-1)//2+i)&1}


def check():
    counts=[coloured_count(n) for n in range(4,9)]
    print("two-colour orbit counts, n=4..8",*counts)
    assert counts==[48,238,3096,38588,1382288]
    for v in [68385,208632831]:
        graph=decode(8,v)
        A=signs(8,graph)
        a,b=[profile(A,[c>>i&1 for i in range(8)]) for c in [99,156]]
        assert a==b
        for c in [99,156]:
            p=[i for i in range(8) if c>>i&1]
            q=[i for i in range(8) if not c>>i&1]
            print("graph",v,"first group mask",c,"degrees",
                  sorted(sum(A[i][j]<0 for j in p) for i in p),
                  "cross signs",sorted({A[i][j] for i in p for j in q}))
        print("identical profile; nonzero terms",len(a))
    # If one sets the variable for the number of vertices equal to one,
    # a triangle with a tail gives a spurious equality at order six.
    p,q=map(polynomial,roots)
    assert p!=q
    def forget(t):
        h=Counter()
        for k,x in t.items():
            h[k[1:]]+=x
        return h
    assert forget(p)==forget(q)
    print("six-vertex near miss; keys (vertices,00,01,11), coefficients")
    for k in sorted(p.keys()|q.keys()):
        if p.get(k,0)!=q.get(k,0):
            print(k,p.get(k,0),q.get(k,0))
    v=[direct(8,expand(4,{(1,2)},0,1,k)) for k in roots]
    print("with two exterior vertices",*v)
    assert v[0]!=v[1] and v[0][:4]==v[1][:4] and v[0][4]-v[1][4]==-32


if __name__=="__main__":
    check()
