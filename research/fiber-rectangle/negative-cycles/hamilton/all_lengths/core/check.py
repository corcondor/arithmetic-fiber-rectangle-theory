"""Exact witnesses for the deterministic lemma. Python >=3.10."""
from itertools import combinations
from functools import cache
from random import Random
if not __debug__:
    raise ValueError('Enable assertions')
V = tuple(range(12))
n = len(V)
pairs = list(combinations(V, 2))
H = set(combinations(V[2:], 2)) | {(0,v) for v in V[2:7]} | {(1,v) for v in V[7:]}
def edge(i,j):
    return (min(i,j),max(i,j))
def neighbors(E):
    return [{v for v in V if edge(u,v) in E} for u in V]
N = neighbors(H)
assert [ab for ab in pairs if not N[ab[0]] & N[ab[1]]] == [(0,1)]
for a,c in pairs:
    for b,d in combinations(N[a]&N[c],2):
        assert (N[a]&N[c])-{b,d} or (N[b]&N[d])-{a,c}
# Bit set of possible path lengths within S with endpoints a,b
@cache
def lengths(a,b,S):
    if a==b:
        return 1
    ans=0
    for v in N[a]:
        if S>>v&1:
            ans |= lengths(v,b,S^(1<<a))<<1
    return ans
for d in range(3):
    for removed in combinations(V,d):
        S = (1<<n)-1-sum(1<<v for v in removed)
        need=(1<<(n-d))-8
        for a,b in combinations(set(V)-set(removed),2):
            assert lengths(a,b,S)&need==need

def insert(B,x):
    while x and x.bit_length() in B:
        x ^= B[x.bit_length()]
    if x:
        B[x.bit_length()] = x
def check(E):
    N=neighbors(E)
    U=[(u,v) for u,v in sorted(E) if not N[u]&N[v]]
    bits={e:1<<i for i,e in enumerate(sorted(E))}
    r=Random(119)
    classes=[]
    for k in range(3,n+1):
        B={}
        T={}
        y=None
        # All triangles. For longer lengths stop only on the unconditional
        # upper bound dim(even cycle space) = |E|-n (there are triangles).
        trials=combinations(V,3) if k==3 else (r.sample(V,k) for _ in range(80000))
        for w in trials:
            C=[edge(w[i-1],w[i]) for i in range(k)]
            if not all(e in E for e in C):
                continue
            x=sum(bits[e] for e in C)
            if k==3:
                insert(T,x)
            if y is None:
                y=x
            insert(B,x^y)
            if k>3 and len(B)==len(E)-n:
                break
        assert y and len(B)==len(E)-n-(len(U) if k==3 else 0)
        if k==3 and E==H:
            assert len(T)==len(E)-n+1
        classes.append(2**(len(E)-n+1-len(B)))
    print('added',sorted(E-H),'uncovered',U,'classes k=3,...,12',classes)
for extra in [set(),{(0,1)},{(0,1),(0,7)},{(0,7)}]:
    check(H|extra)
print('PASS')
