"""Full-vector collision bound using a vertex cover of the negative edges.

No numerical estimates in the finite bound. In particular the printed floor
of a base-2 logarithm is obtained from bit_length of a positive integer.
"""
from math import comb, factorial, gcd, perm
from itertools import combinations, permutations
from random import Random
from functools import lru_cache
from collections import Counter
if not __debug__:
    raise RuntimeError("Run without -O")


@lru_cache(None)
def divisor(j,k):
    # The p=1 terms divide all the terms with the same number i of edges.
    g = 2**(j-1) if j<=2*k else 0
    for i in range(1,min(2*k,j-1)+1):
        g = gcd(g, 2**(i-1)*factorial(j-i-1))
    assert g>0 and g%factorial(max(0,j-2*k-1))==0
    return g


def bound(n,k):
    """Rigorous finite lower bound on M_n, n>=3k."""
    assert 1<=k<=n//3
    possible=1
    for j in range(3,3*k+1):
        possible *= 1 + perm(n,j)//(2*j*divisor(j,k))
    # For each permutation the positive clique determines all its switching
    # signs up to a common sign; at most 2^k normalized choices remain.
    signings=1<<(k*(n-k)+comb(k,2))
    denom=possible*factorial(n)*(1<<k)
    return (signings+denom-1)//denom


def predict(n,k,initial):
    """b_3 through b_{3k} determine all following entries."""
    assert len(initial)==3*k-2
    row=[factorial(n-j)*initial[j-3] for j in range(2*k+1,3*k+1)]
    final=[]
    while row:
        final.append(row[-1])
        row=[y-x for x,y in zip(row,row[1:])]
    ans=list(initial)
    for j in range(3*k+1,n+1):
        for i in range(k-2,-1,-1):
            final[i]+=final[i+1]
        b,r=divmod(final[0],factorial(n-j))
        assert r==0
        ans.append(b)
    return tuple(ans)


def check(n,k,v):
    assert predict(n,k,v[:3*k-2])==v
    for j,b in enumerate(v,3):
        assert b%divisor(j,k)==0


def test_small(n,k):
    # Every undirected simple cycle, tallying the mask of its edges touching the cover.
    E={p:1<<j for j,p in enumerate((p for p in combinations(range(n),2) if p[0]<k))}
    N=1<<len(E)
    data=[]
    for j in range(3,n+1):
        a=[0]*N
        for S in combinations(range(n),j):
            for r in permutations(S[1:]):
                if r[0]>r[-1]:
                    continue
                c=(S[0],)+r
                mask=sum(E.get(tuple(sorted([c[t-1],c[t]])),0) for t in range(j))
                a[mask]+=1
        # For all possible negative subgraphs in parallel.
        m=1
        while m<N:
            for i in range(0,N,2*m):
                for z in range(i,i+m):
                    x,y=a[z],a[z+m]
                    a[z],a[z+m]=x+y,x-y
            m*=2
        assert a[0]==perm(n,j)//(2*j)
        data.append([(a[0]-t)//2 for t in a])
    for v in zip(*data):
        check(n,k,v)
    print("n",n,"k",k,":",N,"signings, direct cycles OK")


def test_more():
    # Distinct implementation: elementary expansion over all edge subsets
    # checked against signed simple paths, on negative graphs with cycles too.
    rng=Random(20261228)
    for n,k in ((8,2),(10,3),(11,3),(13,4)):
        E=[p for p in combinations(range(n),2) if p[0]<k]
        for _ in range(6):
            neg=rng.sample(E,min(12,len(E)))
            v=direct(n,neg)
            assert expansion(n,neg)==v
            check(n,k,v)
        print("n",n,"k",k,": direct paths vs. expansion, six examples OK")


def direct(n,E):
    A=[[1]*n for _ in range(n)]
    for u,v in E:
        A[u][v]=A[v][u]=-1
    ans=[0]*(n+1)
    for root in range(n-2):
        m=n-root-1
        D=[[0]*m for _ in range(1<<m)]
        for mask in range(1,1<<m):
            k=mask.bit_count()+1
            for u in range(m):
                if mask>>u&1:
                    h=mask^(1<<u)
                    j=root+1+u
                    val=(sum(D[h][t]*A[root+1+t][j] for t in range(m) if h>>t&1)
                         if h else A[root][j])
                    D[mask][u]=val
                    if k>=3:
                        ans[k]+=val*A[root][j]
    return tuple((perm(n,j)//(2*j)-ans[j]//2)//2 for j in range(3,n+1))


def expansion(n,E):
    P=Counter()
    Z=Counter()
    for i in range(1,len(E)+1):
        for F in combinations(E,i):
            a={}
            for u,v in F:
                a.setdefault(u,[]).append(v)
                a.setdefault(v,[]).append(u)
            if any(len(adj)>2 for adj in a.values()):
                continue
            unseen=set(a)
            components=[]
            while unseen:
                todo=[unseen.pop()]
                path=False
                while todo:
                    x=todo.pop()
                    path |= len(a[x])==1
                    for y in a[x]:
                        if y in unseen:
                            unseen.remove(y)
                            todo.append(y)
                components.append(path)
            if all(components):
                P[i,len(components)]+=1
            elif len(components)==1:
                Z[i]+=1
    return tuple((-2)**(j-1)*Z[j]+sum((-2)**(i-1)*2**(p-1)*factorial(j-i-1)*
                comb(n-i-p,j-i-p)*count for (i,p),count in P.items() if i+p<=j)
                for j in range(3,n+1))


if __name__=="__main__":
    for n in range(4,9):
        for k in range(1,n//3+1):
            test_small(n,k)
    test_more()
    for n,k in ((2048,23),(4096,43),(10000,95),(16384,146)):
        print("n",n,"k",k,": M_n >= 2^"+str(bound(n,k).bit_length()-1))
