"""Independent checks for the two 12-vertex trees. Run with python -B check_forest_h.py."""
from collections import Counter
from itertools import combinations
from math import comb, factorial

A = ((0,8),(0,1),(1,2),(1,5),(2,3),(2,4),(5,6),(5,7),(8,9),(8,11),(9,10))
B = ((0,6),(0,10),(0,1),(1,2),(1,5),(2,3),(2,4),(6,7),(7,8),(7,9),(10,11))

def adjacency(n, E):
    N = [set() for _ in range(n)]
    for i,j in E:
        assert i != j and j not in N[i]
        N[i].add(j)
        N[j].add(i)
    return N

def table(E):
    # 11 simple edges on 12 vertices. Check connectedness before using acyclicity.
    N = adjacency(12,E)
    reached = {0}
    for i in range(11):
        reached |= set().union(*(N[j] for j in reached))
    assert len(E) == 11 and len(reached) == 12
    counts = Counter()
    for k in range(1,12):
        for F in combinations(E,k):
            degrees = Counter(v for e in F for v in e)
            if max(degrees.values()) <= 2:
                counts[k,len(degrees)-k] += 1
    return counts

def negative_vector(n,counts):
    return tuple(sum((-2)**(k-1)*c*2**(p-1)*factorial(j-k-1)*comb(n-k-p,j-k-p)
                     for (k,p),c in counts.items() if k+p<=j) for j in range(3,n+1))

def direct(n,E):
    # Signed traversal sums grouped by the least vertex, followed by conversion to unrooted counts.
    N = adjacency(n,E)
    signed = [0]*(n+1)
    for root in range(n-2):
        row = {(1 << root, root):1}
        for j in range(2,n-root+1):
            new = Counter()
            for (mask,v),weight in row.items():
                for w in range(root+1,n):
                    if (1 << w) & mask == 0:
                        new[mask | (1 << w), w] += (-weight if w in N[v] else weight)
            if j >= 3:
                signed[j] += sum(-w if v in N[root] else w for (_,v),w in new.items())
            row = new
    return tuple((comb(n,j)*factorial(j-1)-signed[j])//4 for j in range(3,n+1))

def histogram(n,E):
    N = adjacency(n,E)
    d = [len(s) for s in N]
    t = [0]*n
    for i,j,k in combinations(range(n),3):
        if (j in N[i]) ^ (k in N[j]) ^ (i in N[k]):
            for v in (i,j,k):
                t[v] += 1
    for v,S in enumerate(N):
        triangles = sum(j in N[i] for i,j in combinations(S,2))
        assert t[v] == len(E)+d[v]*(n-d[v])-2*sum(d[u] for u in S)+4*triangles
    return Counter(t)

def moments(h):
    return [sum(c*t**p for t,c in h.items()) for p in range(4)]

def union(k,r,F=()):
    E = [(u+12*i,v+12*i) for i in range(k) for u,v in (B if i<r else A)]
    E.extend((u+12*k,v+12*k) for u,v in F)
    return E

def check():
    assert __debug__, "Run with assertions enabled"
    P = table(A)
    assert P == table(B)
    assert len(P)==27
    vector = negative_vector(12,P)
    assert vector == direct(12,A) == direct(12,B)
    print("Nonzero cells:", len(P), "per tree. Subsets tested per tree:",2**11-1)
    print("b_3 to b_12:", vector)
    for label,T in [('A',A),('B',B)]:
        h = histogram(12,T)
        print(label, "h:", dict(sorted(h.items())), "moments 0..3:", moments(h))
    cases = 0
    for k in range(1,6):
        for extra,F in [(0,()),(1,()),(7,()),(3,((0,1),(0,2),(1,2))),(4,((0,1),(1,2),(2,3),(3,0)))]:
            n = 12*k+extra
            h0 = histogram(n,union(k,0,F))
            for r in range(k+1):
                E = union(k,r,F)
                h = histogram(n,E)
                x = len(E)+3*n-25
                delta = h.copy()
                delta.subtract(h0)
                assert {u:c for u,c in delta.items() if c} == {
                    x+j:r*c for j,c in [(0,-1),(2,2),(6,-2),(8,1)] if r*c}
                assert [a-b for a,b in zip(moments(h),moments(h0))] == [0,0,0,96*r]
                if not F:
                    assert h[x+8]==r
                if F and n==15:
                    assert direct(n,E) == direct(n,union(k,0,F))
                cases += 1
    print("Block and background cases:", cases, "PASS")

if __name__ == "__main__":
    check()
