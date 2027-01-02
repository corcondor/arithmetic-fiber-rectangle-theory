"""Within the existing even-order collision tables, add the parity deck.
No signings are enumerated anew. Python 3.10+, standard library.
Order is by size of matching. k=0 is the original full negative cycle vector.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import comb
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Run with assertions, without -O")

ROOT = Path(__file__).resolve().parent
DATA = (ROOT if (ROOT/'results').is_dir() else ROOT.parent)/'results'
TARGET = {8:(243,233,11),10:(33120,32593,599),12:(87723296,87684615,39068)}


def build(n, mask):
    m = [0]*n
    for i in range(2,n):
        x = (mask & ((1 << (i-1))-1)) << 1
        mask >>= i-1
        m[i] = x
        while x:
            z = x & -x
            m[z.bit_length()-1] |= 1 << i
            x -= z
    assert not mask
    return m


def deck(n, mask, b3):
    a = build(n, mask)
    allv = (1 << n)-1

    @lru_cache(None)
    def match(s):
        if not s:
            return 1
        h = s & -s
        v = s ^ h
        z = match(v)
        vlist = a[h.bit_length()-1] & v
        while vlist:
            t = vlist & -vlist
            z ^= match(v ^ t) << 1
            vlist -= t
        return z

    p = [match(allv ^ (1 << i)) for i in range(n)]
    match.cache_clear()
    assert all(h & 1 and h < 1 << (n//2) for h in p)
    assert sum((h >> 1) & 1 for h in p) % 4 == b3 % 4
    # Independent check of the whole list using its 0-th entry and A^j 1.
    # Over F_2 the adjugate diagonal of I+tA is det(I+tA) times
    # sum_j (A^j 1) t^(2j). Vertex 0 is isolated, so p[0] is the
    # full matching polynomial written with exponent i for matchings of size i.
    w = allv
    v = [0]*n
    for j in range(n//2):
        for i in range(n):
            if w >> i & 1:
                v[i] ^= p[0] << j
        w = sum(((row & w).bit_count() % 2) << i for i, row in enumerate(a))
    assert p == [h & ((1 << (n//2))-1) for h in v]
    cols = [sum(((h >> j) & 1) << i for i, h in enumerate(p)) for j in range(n//2)]
    assert all((u & v).bit_count() % 2 == 0 for u in cols for v in cols)
    return [h >> 1 for h in p]



def predicted(n, vals):
    # n even, vals begin at b3
    if n == 4:
        return vals[0]
    q = vals[3]-(n-5)*vals[2]
    assert vals[0] % 2 == 0 and q % 8 == 0
    return ((n+1)*vals[0]+q//2) % 8


def inner_bits(terms, n):
    return tuple(sum(u >> j & 1 for u in terms) for j in range(n//2-1))


def small(quick):
    from parity_check import graph, ncv, reduced
    from random import Random
    def measure(a):
        edges = sum(row.bit_count() for row in a)//2
        return sum((edges-row.bit_count()) % 2 for row in a)
    def exam(a):
        b = tuple(ncv(a)[3:])
        N = measure(a)
        assert predicted(len(a), b) == N % 8
        if len(a)>=6:
            e = sum(r.bit_count() for r in a)//2
            deg = [r.bit_count() for r in a]
            m2 = comb(e,2)-sum(comb(t,2) for t in deg)
            N2 = sum((m2-e*deg[j]+sum(t for h,t in enumerate(deg) if row>>h&1))%2
                     for j,row in enumerate(a))
            assert predicted2(len(a),b)==N2%4
        return b, N
    for n in [4,6]:
        vals = {z:exam(reduced(n,z)) for z in range(1 << comb(n-1,2))}
        sufficient = []
        for t in range(1,n-1):
            for jlist in combinations(range(3,n+1),t):
                shown = {}
                for b, N in vals.values():
                    j = tuple(b[i-3] for i in jlist)
                    if shown.setdefault(j, N) != N:
                        break
                else:
                    sufficient.append(jlist)
        print("small", n, len(vals), "sufficient", sufficient)
        assert sufficient == ([(3,), (3,4)] if n == 4 else
                              [(3,4,5),(3,5,6),(3,4,5,6)])
        if n == 6:
            print("order 6 example", vals[28], vals[30])
    a = [(0,1),(0,2),(2,3),(2,5),(0,6),(4,7)]
    b = [(0,1),(0,2),(0,3),(3,4),(4,6),(6,7)]
    for n in (8,10,12):
        ba, na = exam(graph(n,a))
        bb, nb = exam(graph(n,b))
        assert (na, nb) == (8,4) and ba[:3] == bb[:3] and ba[3] != bb[3]
        print("forests", n, "common", ba[:3], "b6", ba[3], bb[3], "N", na, nb)
    for mask,N in ((201927,8),(1968255,0)):
        vals, z = exam(reduced(8,mask))
        assert vals == (28,108,336,824,1440,1296) and z == N
        print("order 8 full",mask,vals,z)
    rng = Random(20261230)
    for n in (8,10,12):
        samples = 2 if quick else 20
        for _ in range(samples):
            a = graph(n,[e for e in combinations(range(n),2) if rng.randrange(2)])
            exam(a)
        print("additional signings", n, samples)



def predicted2(n, vals):
    z = vals[2]-(n-4)*vals[1]
    assert z % 8 == 0
    return (z//4) % 4


def more_examples(quick):
    from parity_check import graph,ncv,reduced,polynomial
    def by_deletion(a):
        n = len(a)
        sums = [0]*(n//2-1)
        for i in range(n):
            h = [0 if i==j else row & ~(1 << i) for j,row in enumerate(a)]
            for j, bit in enumerate(polynomial(h)[1:-1]):
                sums[j] += bit
        return tuple(sums)
    def measure(a):
        b = tuple(ncv(a)[3:])
        s = by_deletion(a)
        n = len(a)
        assert s[0] % 8 == predicted(n,b) and s[1] % 4 == predicted2(n,b)
        return b,s
    old = {}
    ex = None
    for m in range(1024):
        b,s = measure(reduced(6,m))
        if b[:2] in old and (old[b[:2]][2][1]-s[1]) % 4 and not ex:
            ex = (old[b[:2]], (m,b,s))
        old[b[:2]] = (m,b,s)
    print("order 6 second coordinate same first two difference",ex)
    f = [(0,1),(1,2),(1,3),(0,4),(4,5),(0,6),(2,7)]
    g = [(0,1),(1,2),(2,3),(2,4),(4,5),(4,6),(3,7)]
    for n in (8,10,12):
        a,x = measure(graph(n,f))
        b,y = measure(graph(n,g))
        assert a[:2]==b[:2] and (x[1]-y[1])%4==2
        print("second coordinate trees",n,a[:3],b[:3],x,y)
    for n,j,mod in ((8,1,8),(10,2,4)):
        seen = False
        with (DATA/("collisions_"+str(n)+".txt")).open(encoding="ascii") as stream:
            for line in stream:
                words = line.split()
                ns = list(map(int,words[n+1:]))
                for p,q in combinations(ns,2):
                    a,b = reduced(n,p),reduced(n,q)
                    x,y = by_deletion(a),by_deletion(b)
                    if (x[j]-y[j]) % mod:
                        u,v = measure(a),measure(b)
                        assert u[0] == v[0] == tuple(map(int,words[2:n]))
                        print("loss",n,j+1,p,q,u[0],x,y)
                        seen = True
                        break
                if seen:
                    break
        assert seen


def series(n):
    I, V, pairs = TARGET[n]
    freq = [Counter() for j in range(n//2)]
    lines = 0
    mod = Counter()
    example = {}
    profile = Counter()
    residue = Counter()
    layer = "12_0_110" if n == 12 else str(n)
    with (DATA/("collisions_"+layer+".txt")).open(encoding="ascii") as stream:
        for line in stream:
            words = line.split()
            assert words[1] == "NCV" and words[n] == "classes"
            size = int(words[0])
            b = int(words[2])
            keys = list(map(int,words[n+1:]))
            assert len(keys) == size
            mult = 2 if n == 12 and b < 110 else 1
            assert n != 12 or b <= 110
            # Simultaneous complementation acts on each polynomial as f(x+1).
            # Equality of any fixed leading prefix is preserved in both directions.
            d = [deck(n, mask, b) for mask in keys]
            lines += 1
            for j in range(n//2):
                h = Counter(tuple(sorted(u & ((1 << j)-1) for u in row)) for row in d)
                for s in h.values():
                    freq[j][s] += mult
            ones = [sum(h & 1 for h in p) for p in d]
            assert all(u%8 == predicted(n, tuple(map(int, words[2:n]))) for u in ones)
            totals = [inner_bits(row,n) for row in d]
            assert all(counts[1]%4 == predicted2(n, tuple(map(int, words[2:n]))) for counts in totals)
            for i,k in combinations(range(size), 2):
                gaps = tuple(abs(u-v) for u,v in zip(totals[i], totals[k]))
                residue[tuple(int(g%4 != 0) for g in gaps)] += 1
                for j, g in enumerate(gaps, 1):
                    profile[j,g] += 1
                delta = abs(ones[i]-ones[k])
                mod[delta] += mult
                if delta and delta not in example:
                    example[delta] = (keys[i], keys[k], ones[i], ones[k], b)
    active = sum(t*f for t,f in freq[0].items())
    one = I-active
    assert one+sum(freq[0].values()) == V
    assert sum(comb(t,2)*f for t,f in freq[0].items()) == pairs
    assert sum(mod.values()) == pairs and all(x % 4 == 0 for x in mod)
    print("n",n,"stored groups",lines,"I",I,"initial tied classes",active)
    print("differences of odd counts (absolute)",sorted(mod.items()),"examples",example)
    print("stored pairs only, absolute weight differences", sorted(profile.items()))
    print("stored pairs only, residue changes mod 4", sorted(residue.items()))
    for j,z in enumerate(freq):
        assert sum(t*f for t,f in z.items()) == active
        print("k",j,"V",one+sum(z.values()),"M",max(z),"pairs",sum(comb(t,2)*f for t,f in z.items()),
              "new singles",z[1],"hist for initial ties",sorted(z.items()),flush=True)


if __name__ == "__main__":
    small('--quick' in sys.argv)
    more_examples('--quick' in sys.argv)
    for n in ((8,10) if '--quick' in sys.argv else TARGET):
        series(n)
    print("PASS")
