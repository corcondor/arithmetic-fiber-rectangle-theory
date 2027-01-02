"""Nineteen-edge obstruction for the all-positive completion. Python 3.10+.
Count reductions on the binary side and tours on the ordinary graph side.
Every calculation is exact. A truth table is stored in increasing bit order.
"""
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product
from math import factorial
from readout import make, triangles, walsh, decode
from mass import match, core


def powerspace(vectors):
    A = {0}
    for x in vectors:
        A |= {u^x for u in A}
    return frozenset(A)


def check_short():
    """All reduced binary dual spaces with the all-one vector through 6."""
    counts = []
    for o in range(1,7):
        one = (1<<o)-1
        spaces = {powerspace([one])}
        for x in range(1,one):
            if min(x.bit_count(),o-x.bit_count())>=3:
                spaces |= {C|frozenset(y^x for y in C) for C in spaces
                           if all((x^y).bit_count()>=3 for y in C)}
        reduced = [H for H in spaces if all(x.bit_count()>=3 for x in H if x)]
        for H in reduced:
            assert len(H)==2 or (o==6 and len(H)==4 and
                                  sum(x.bit_count()==3 for x in H)==2)
        counts.append(len(reduced))
    assert counts == [0,0,1,1,1,11]
    print("reduced dual spaces for o=1..6",counts)


def canonical(B,k):
    return min(tuple(sorted(sum(1<<p[i] for i in range(k) if m>>i & 1)
                            for m in B)) for p in permutations(range(k)))


def enumerate_cores(k,cap):
    """Row degree at least three. At k=4 the only even column is 1111."""
    cores = set()
    poss = [m for m in range(1,1<<k) if m.bit_count()%2]
    for o in range(7,2*(cap-(7*k+1)//2)+1):
        for B in combinations_with_replacement(poss,o):
            for d in range(2 if k==4 else 1):
                b = B+(15,)*d
                e = sum(x.bit_count() for x in b)
                degree = [sum(t>>i&1 for t in b) for i in range(k)]
                if min(degree)<3:
                    continue
                j = e+(sum(x%2 for x in degree)+1)//2+(o+1)//2
                if j<=cap:
                    cores.add((j,canonical(b,k)))
    return sorted(cores)


def dual(B,k):
    """After summing the even columns, restrict the allowed row labels."""
    masks = set()
    for v in range(1<<k):
        if any(not x.bit_count()%2 and (v&x).bit_count()%2 for x in B):
            continue
        masks.add(sum(((x&v).bit_count()%2)<<i for i,x in enumerate(B)
                      if x.bit_count()%2))
    return masks


def matrix_cores():
    a = enumerate_cores(3,15)
    b = enumerate_cores(4,19)
    assert len(a)==2 and len(b)==23
    hard = []
    for j,B in b:
        C = dual(B,4)
        o = sum(x.bit_count()%2 for x in B)
        if o>8:
            assert o==10 and sum(t.bit_count()==3 for t in B)==1
            continue
        if len(C)==16 and min(x.bit_count() for x in C if x)>=3:
            hard.append((j,B))
    A = [1,2,4,8,14,13,11]
    assert set(hard)=={(19,canonical(A,4)),(19,canonical(A+[1],4))}
    print("15 candidates",a)
    print("18 and 19 candidates",sorted(Counter(j for j,B in b).items()))
    print("surviving 19 types",sorted(hard))
    # With no dummy and flat magnitudes the 20-edge candidate is forced.
    candidates = [(j,B) for j,B in enumerate_cores(4,20)
                  if sum(x.bit_count()%2 for x in B)%2==0 and
                  len(set(B))==len(B)]
    assert candidates == [(20,(1,2,4,7,8,11,13,14))]
    print("flat reduced 20 candidate",candidates)
    # Weight-one rows can give the other type, with one isolated edge.
    # Check the two distinct costs before any row reduction.
    B = A + [16]
    assert sum(m.bit_count() for m in B)==14 and len(B)==8
    assert sorted(sum(m>>r&1 for m in B) for r in range(5))==[1,3,3,3,4]


def dfs(edges):
    """Fix the starting edge and its direction. Count Euler tours."""
    adj = [[] for _ in range(13)]
    for i,(u,v) in enumerate(edges):
        adj[u].append((v,1<<i))
        adj[v].append((u,1<<i))
    start,nxt = edges[0]
    def walk(v,left):
        if not left:
            return int(v==start)
        total = 0
        for u,b in adj[v]:
            if left & b:
                total += walk(u,left^b)
        return total
    return walk(nxt,(1<<len(edges))-2)


def opened(n):
    """Use only stubs at the eight column endpoints. Reject closed circuits."""
    L = [[] for _ in range(12)]
    for i,(u,v) in enumerate(core(n)):
        L[u].append(i)
        L[v].append(i)
    for v in range(4,12):
        L[v].append(n-4+v-4)
    k = {15:4,19:7,20:8}[n]
    assert sum(len(p)==4 for p in L)==k and all(len(p) in (0,2,4) for p in L)
    counts = Counter()
    for pairs in product(*(list(match(A)) for A in L)):
        parent = list(range(n+4))
        def find(i):
            while i!=parent[i]:
                i = parent[i]
            return i
        closed = 0
        for pairing in pairs:
            for i,j in pairing:
                u,v = find(i),find(j)
                closed += (u==v)
                parent[u] = v
        counts[closed] += 1
    assert sum(counts.values()) == 3**k
    print("closed circuits before rejoining",sorted(counts.items()))
    return counts[0]*8*factorial(3)


def tours(n):
    print('degree',n)
    a = opened(n)
    hist = Counter(dfs(core(n)+list(M)) for M in match(tuple(range(4,12))))
    print("tours per matching, frequency",sorted(hist.items()))
    b = sum(x*n for x,n in hist.items())
    assert len(list(match(tuple(range(4,12)))))==sum(hist.values())==105
    assert a==b=={15:3744,19:94848,20:284544}[n]
    print("total by both methods",a)
    return a


def from_hist(q, H):
    """Recover d and K from the multiset alone."""
    W = decode(q,[sum(s)//2 for s in H])
    if max(W)==q:
        return [0]*(q-1)
    residue = (W[0]+1)%4
    stars = [s for s in H if 0 not in s and sum(2*k>q for k in s)==q]
    assert len(stars)==q-1
    d = []
    for s in stars:
        U = 0
        for k in s:
            if 2*k>q:
                u = 2*q+1-2*k
                sign = 1 if u%4==residue else -1
                U += sign*(sign*u-1)**2
        assert U%q==0 and (q-U//q)%4==0
        d.append((q-U//q)//4)
    return sorted(d)


def direct_d(q,f):
    return sorted(sum(((f>>u)^(f>>v)^(f>>(u^v)))&1 for v in range(q))//2
                  for u in range(1,q))


def recover16():
    for q in (4,8,16,32,64):
        tests = (range(0,1<<q,2) if q<=8 else
                 [0,2,6,14,30,126,0x1234,0x6da74a48,0x655bcbba,0x33acff94,
                  0x17848271639f1a12])
        c = 0
        for table in tests:
            f = table & ((1<<q)-1)
            H = triangles(make(q,f))[1]
            d = from_hist(q,H)
            assert d == direct_d(q,f)
            c += 1
        print("edge histograms recover d and K, q",q,"tests",c)


def triples(q):
    count = Counter()
    for x,y,z in combinations(range(1,q),3):
        if x^y == z:
            continue
        count[sum(1<<i for i in powerspace([x,y,z]))] += 1
    assert set(count.values())=={28}
    return tuple(count)


def examples(C):
    V = triples(64)
    assert len(V)==1395
    f = sum((((x>>3)&x).bit_count()%2)<<x for x in range(64))
    g = f ^ sum(1<<x for x in range(64) if x%8==7)
    assert triangles(make(64,f))==triangles(make(64,g))
    print("K129 tables",hex(f),hex(g))
    counts = Counter()
    for h in range(0,256,2):
        b = f ^ sum(h<<(8*t) for t in range(8))
        assert set(walsh(64,b))=={-8,8}
        nu = sum((b&S).bit_count()&1 for S in V)
        assert nu == 512*(h.bit_count()&1)
        counts[nu] += 1
    print("128 flat tables by nu",sorted(counts.items()))
    # Sum over all 64^3 labelled kernel solutions directly.
    for table in (f,g):
        a = [(-1)**(table>>i&1) for i in range(64)]
        s = sum(a[x]*a[y]*a[z]*a[x^y]*a[y^z]*a[z^x]*a[x^y^z]
                for x,y,z in product(range(64),repeat=3))
        nu = sum((table&S).bit_count()&1 for S in V)
        assert s==64**3-336*nu
        print("kernel sum",s,"nu",nu)
    delta = -C*64**4*512
    assert delta == -68438001759289344
    print("delta b19, cubic minus quadratic",delta)
    for table in (f,g):
        affine = set()
        for S in V:
            points = [i for i in range(64) if S>>i&1]
            for shift in range(64):
                flat = sum(1<<(x^shift) for x in points)
                affine.add(flat)
        assert len(affine)==8*1395
        nu = sum((table&S).bit_count()&1 for S in affine)
        assert nu==(0 if table==f else 4096)
        print("all affine 3-flats",len(affine),"odd",nu)
    c20 = 7967232*64**4*(2*4096-64*512)
    assert c20 == -3285024084445888512
    print("delta b20 without extra column, including subdivided term",c20)


if __name__ == "__main__":
    check_short()
    matrix_cores()
    recover16()
    A,B,C = [tours(j) for j in (15,19,20)]
    assert A//96==39 and 84*B==7967232 and 56*C==15934464 and C==3*B
    split = sum(dfs(core(20,True)+list(M)) for M in match(tuple(range(4,12))))
    assert split==B
    print("subdivided tours",split)
    examples(84*B)
