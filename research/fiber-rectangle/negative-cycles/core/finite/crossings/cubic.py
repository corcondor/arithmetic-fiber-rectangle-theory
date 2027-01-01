"""Exact cubic exchange tests. Unordered graph edges have separate labels.
No external modules. See cubic.md for trace and vertex conventions.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, prod


def edges_of(m):
    while m:
        bit = m & -m
        yield bit.bit_length()-1
        m ^= bit


def cycles(p):
    z, used = 0, 0
    for j in range(len(p)):
        if not used >> j & 1:
            z += 1
            while not used >> j & 1:
                used |= 1 << j
                j = p[j]
    return z


def order_trace(h, edges, colors=(2, 3)):
    """Integrate over exchange-word orders with scalar terms expanded.
    For any kept subset S the induced order is uniform on S.
    No local f,d tensors, coloring, or Bernoulli numbers enter.
    """
    r = len(edges)
    dp = [{tuple(range(h)): 1}]
    result = Counter()
    for mask in range(1 << r):
        if mask:
            cur = Counter()
            for j in edges_of(mask):
                a, b = edges[j]
                for p, v in dp[mask ^ (1 << j)].items():
                    z = list(p)
                    z[a], z[b] = z[b], z[a]
                    cur[tuple(z)] += v
            dp.append(cur)
        k = mask.bit_count()
        assert sum(dp[mask].values()) == factorial(k)
        for p, v in dp[mask].items():
            result[k + cycles(p)] += v*(-1)**(r-k)*(factorial(r)//factorial(k))
    return {n: Q(sum(v*n**j for j, v in result.items()), factorial(r)*n**(h+r))
            for n in colors}


def adj(h, edges):
    a = [[] for _ in range(h)]
    for j, (x, y) in enumerate(edges):
        assert x != y
        a[x].append(j)
        a[y].append(j)
    assert all(len(t) == 3 for t in a)
    return a


def parity(triple):
    return (-1)**sum(x > y for x, y in combinations(triple, 2))


def curve_sets(h, edges, spanning=False):
    """All disjoint simple even cycles, including two parallel edges.
    Orient by walking from an arbitrary start. Vertex orders index edges.
    """
    a = adj(h, edges)
    for mask in range(1 << len(edges)):
        f = [tuple(i for i in b if mask >> i & 1) for b in a]
        if any(len(t) not in ((2,) if spanning else (0, 2)) for t in f):
            continue
        rotation = [tuple(t) for t in a]
        unused = {v for v in range(h) if f[v]}
        support = sum(1 << v for v in unused)
        ls = []
        while unused:
            v = min(unused)
            i = f[v][0]
            size = 0
            while v in unused:
                unused.remove(v)
                size += 1
                j = sum(f[v])-i
                rotation[v] = (i, j, sum(a[v])-i-j)
                v = sum(edges[j])-v
                i = j
            ls.append(size)
        if all(l % 2 == 0 for l in ls):
            yield mask, tuple(sorted(ls)), support, prod(map(parity, rotation))


@lru_cache(None)
def bernoulli(n):
    if not n:
        return Q(1)
    return -sum(comb(n+1, j)*bernoulli(j) for j in range(n))/(n+1)


def b(l):
    assert l >= 2 and l % 2 == 0
    return 2**l * abs(bernoulli(l))/factorial(l)


def ribbon(h, edges, support, ns):
    """Contract oriented f tensors on support, d tensors elsewhere.
    Every half edge is kept in the face permutation. An omitted swap
    identifies the two indices separately at either end.
    """
    a, r = adj(h, edges), len(edges)
    assert support.bit_count() % 2 == 0
    # Scalar contractions incident to f vanish by antisymmetry.
    allowed = [i for i, (u,v) in enumerate(edges)
               if not (support & ((1 << u) | (1 << v)))]
    triples = [tuple(2*k+int(edges[k][1] == v) for k in g)
               for v,g in enumerate(a)]
    counts = Counter()
    for choices in range(1 << len(allowed)):
        om = sum(1 << allowed[j] for j in edges_of(choices))
        edge = [2*k + (s ^ (1-(om >> k & 1))) for k in range(r) for s in range(2)]
        for rev in range(1 << h):
            rot = [0]*(2*r)
            for v, (i, j, k) in enumerate(triples):
                if rev >> v & 1:
                    j, k = k, j
                rot[i], rot[j], rot[k] = j, k, i
            faces = cycles(tuple(rot[j] for j in edge))
            counts[faces-om.bit_count()] += (-1)**((rev & support).bit_count()+om.bit_count())
    return {n: Q((-1)**(support.bit_count()//2), 2**(r-h)) *
            sum(v*Q(n)**p for p, v in counts.items()) for n in ns}


def kernel_trace(h, edges, ns):
    weights = Counter()
    for _, ls, support, orient in curve_sets(h,edges):
        weights[support] += orient * prod(b(l) for l in ls)
    ans = Counter()
    for support, w in weights.items():
        a = ribbon(h,edges,support,ns)
        for n in ns:
            ans[n] += w * a[n]
    return {n: ans[n]/(2**(h//2)*n**h) for n in ns}


def tait(h, edges):
    """Direct proper edge colorings by a backtracking search."""
    a = adj(h, edges)
    colors, used = [None]*len(edges), [0]*h
    def rec(j):
        if j == len(edges):
            yield prod(parity([colors[i] for i in t]) for t in a)
            return
        u,v = edges[j]
        for color in range(3):
            k = 1 << color
            if (used[u] | used[v]) & k:
                continue
            used[u] |= k
            used[v] |= k
            colors[j] = color
            yield from rec(j+1)
            used[u] ^= k
            used[v] ^= k
    return Counter(rec(0))


def hamilton(h, edges):
    """Unoriented spanning cycles, by labeled edges, anchored at 0."""
    a = adj(h, edges)
    def visit(v, seen, first):
        s = 0
        for j in a[v]:
            u = sum(edges[j])-v
            if not u:
                s += int(seen == (1 << h)-1 and j > first)
            elif not seen >> u & 1:
                s += visit(u, seen | (1 << u), j if first is None else first)
        return s
    return visit(0,1,None)


def prism(k):
    return [(a+i, a+(i+1)%k) for i in range(k) for a in (0,k)] + [(i,i+k) for i in range(k)]


def mod(v,p):
    v = Q(v)
    return (v.numerator * pow(v.denominator, -1, p)) % p


def run():
    assert [b(l) for l in (2,4,6,8)] == [Q(1,3), Q(1,45), Q(2,945), Q(1,4725)]
    # For a direct sign comparison, use a consistent cyclic order at both ends
    # only when it is convenient. Changing any local order flips both signs.
    graphs = [('theta',2,[(0,1)]*3,True), ('K4',4,list(combinations(range(4),2)),True),
              ('prism3',6,prism(3),True), ('K33',6,[(i,j) for i in range(3)
                                                       for j in range(3,6)],False),
              ('cube',8,prism(4),True), ('prism5',10,prism(5),True),
              ('prism6',12,prism(6),True)]
    for name,h,edges,plane in graphs:
        co = tait(h,edges)
        G = list(curve_sets(h,edges,True))
        hc = hamilton(h,edges)
        assert sum(ls == (h,) for _,ls,_,_ in G) == hc
        assert sum(2**len(ls) for _,ls,_,_ in G) == sum(co.values())
        signed = co[1]-co[-1]
        assert signed == (-1)**(h//2)*sum(orient*2**len(ls) for _,ls,_,orient in G)
        wt = sum((orient*prod(b(l) for l in ls) for _,ls,_,orient in G),Q())
        val2 = signed*wt/2**len(edges)
        if plane:
            assert abs(signed) == sum(co.values()) > 0
            assert (-1)**(h//2)*val2 > 0
        print(name, 'Tait', sum(co.values()), 'signed abs', abs(signed), 'Hamilton', hc,
              'trace SU2', val2)
        if h+1 in [3,5,7,11,13]:
            p=h+1
            ham_sign=sum(orient for _,ls,_,orient in G if ls == (h,))
            res=mod(p*val2*2**len(edges),p)
            assert res == (-1)**(h//2+1)*signed*ham_sign % p
            if plane:
                assert res == -sum(co.values())*hc % p
            print('  mod',p,'spin residue',res)
        if h <= 6:
            ns = (2,3,4,5,7)
            word = order_trace(h,edges,ns)
            ans = kernel_trace(h,edges,ns)
            assert word == ans and ans[2] == val2, (name, word, ans)
            print('  word/ribbon agreement for N =',*ns,'trace SU3',ans[3])
            fval = ribbon(h,edges,(1 << h)-1,ns)
            assert fval[2] == signed
            for n in ns:
                if n % p:
                    assert mod(p*2**(h//2)*n**h*ans[n],p) == (
                        (-1)**(h//2+1)*mod(fval[n],p)*ham_sign)%p
            if name=='K33':
                assert ans[2]==0
    print('all exact checks passed')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    run()
