"""Negative lines and the first two cycle lengths past the eighth moment.
Run python -B src/lines16.py. With --quick use the precomputed lift table.
Independent computations use line degrees, Walsh sums, set partitions, and
signed-cycle coefficients indexed by the linear types of small subsets.
"""
from collections import Counter
from contextlib import redirect_stdout, redirect_stderr
from functools import reduce
from io import StringIO
from itertools import combinations, permutations, product
from math import comb, factorial, prod
from operator import xor
import sys
from phase_check import (T, Tslow, bits, closed_sums, data, invariant,
                         orbit_table, transform, walsh)
from lift_types import F, G, emit

if not __debug__:
    raise RuntimeError("Keep assertions enabled.")


def partition(n, k, a=(), b=0):
    """Restricted growth strings. No labelling factor for the blocks."""
    if len(a) == n:
        if b == k:
            yield a
        return
    if n - len(a) < k - b:
        return
    for x in range(min(b+1, k)):
        yield from partition(n, k, a+(x,), max(b, x+1))


def layout(k, aux, split):
    """Cyclic column runs. Preserve distinct slots even with the same row."""
    g = k+len(aux)
    ends = []
    cols = [[] for _ in range(g)]
    n = 0
    for i in range(g):
        cols[i].append(n)
        n += int(i in split)
        cols[(i+1) % g].append(n)
        n += 1
    for i, c in enumerate(cols):
        if i not in aux:
            ends.extend(c)
    assert len(ends) == 2*k and n == g+len(split)
    return n, ends, [cols[i] for i in aux]


def single(n, ends, col):
    # One remaining ternary factor, before expansion of 1+w.
    triples = combinations(range(10), 3) if not col else ((i,) for i in range(8))
    choices = [col+[ends[i] for i in t] for t in triples]
    total = Counter()
    for k in [3, 4]:
        for a in partition(n, k):
            dist = Counter(a[i] for i in col+ends)
            d = sorted(dist.values())
            if d not in [[3,3,4], [1,3,3,3]]:
                continue
            mass = prod(factorial(a.count(x)-1) for x in set(a))
            for t in choices:
                if len(set(a[i] for i in t)) == 3 and min(dist[a[i]] for i in t) >= 3:
                    total[k] += mass
    return (total[3], total[4])


def places():
    n, e, _ = layout(5, (), (0,))
    assert single(n, e, []) == (432, 0)
    # 5 splits, shift and direction divisor 10, mu_col = 2, mu_row < 0.
    assert 5*432*2//(2*10) == 216
    for u in [1, 2]:
        cases = Counter()
        for a in combinations(range(5), u):
            n, e, (A,) = layout(4, (0,), a)
            cases[(len({0,4}.intersection(a)), *single(n, e, A))] += 1
        print("One auxiliary, splits", u, sorted(cases.items()))
        if u == 1:
            assert sum(v*r for (_,v,w),r in cases.items()) == 156
            assert all(w == 0 for (_,v,w) in cases)
        else:
            assert cases == Counter({(2,240,36):1, (1,228,36):6, (0,288,72):3})
            assert sum(v*r for (_,v,w),r in cases.items()) == 2472
            assert sum(w*r for (_,v,w),r in cases.items()) == 468
    two = Counter()
    for aux in combinations(range(6), 2):
        n, e, (A, B) = layout(4, aux, ())
        # Exactly one column is kept as the +1 term.
        a1, b1 = single(n, e, A)
        a2, b2 = single(n, e, B)
        assert b1 == b2 == 0
        # Both auxiliary columns are attached to distinct endpoints.
        same = diff = ways = 0
        for a in partition(n, 3):
            if any(a.count(z) != 2 for z in range(3)):
                continue
            x, y = ({a[t] for t in U} for U in (A,B))
            if len(x) < 2 or len(y) < 2:
                continue
            same += (x == y)
            diff += (x != y)
            for i, j in permutations(range(8), 2):
                ways += int(a[e[i]] not in x and a[e[j]] not in y)
        assert ways == 12*same+9*diff
        two[(bool(set(A).intersection(B)), same, diff, ways, a1+a2)] += 1
    print("Two auxiliary columns", sorted(two.items()))
    assert sum(r*w for (_,s,d,w,v),r in two.items()) == 1404
    assert sum(r*v for (_,s,d,w,v),r in two.items()) == 936
    assert 1404*2 == 117*24 and 936 == 39*24
    assert 39*38+618+216-39 == 2277

def funcs(f, m, slow=False):
    q = 1 << m
    L = range(q)
    s = [1-2*((f >> i) & 1) for i in L]
    graph = [[v for v in L if s[u]*s[v]*s[u ^ v] < 0] for u in L]
    d = [len(g)//2 for g in graph]
    tri = [(u, v, u ^ v) for u in L for v in graph[u] if u < v < (u ^ v)]
    incidence = Counter(u for a in tri for u in a)
    assert all(len(graph[u]) == 2*d[u] == 2*incidence[u] for u in L)
    w = walsh(q, f)
    r = [(q-4*d[u])*s[u] for u in L]
    c = [sum(r[v]*s[u ^ v] for v in L) for u in L]
    assert transform(r) == [v*v for v in w]
    assert transform(c) == [v**3 for v in w]
    D = [sum(d[v] for v in graph[u]) for u in L]
    A = sum(s[u]*r[u] for u in L)
    assert [s[u]*c[u] for u in L] == [A-4*q*d[u]+8*D[u] for u in L]
    I = invariant(q, f)
    E = sum(t**4 for t in r)*q**3
    t = T(f, (2,2,2), q)
    if slow:
        assert t == Tslow(f, (2,2,2), q)
        assert I == Tslow(f, (2,2,3), q)+3*t
        assert E == sum((w[x]*w[y]*w[z]*w[x ^ y ^ z])**2
                        for x,y,z in product(L, repeat=3))
    J = 2*sum(d[u]**2 * D[u] for u in L)-(q+3)*sum(a**3 for a in d)
    K = sum(comb(a, 2)**2 for a in d)
    return (tuple(sorted(w)), I, E, t, J, K, tuple(sorted(d[1:])),
            sum(d[u]*D[u] for u in L))


def prediction(m, a, b):
    q = 1 << m
    I,E,t,J,K = [x-y for x,y in zip(a[1:6], b[1:6])]
    p = [sum(x**i for x in a[0])-sum(y**i for y in b[0]) for i in range(11)]
    assert not any(p[:9]) and a[-1] == b[-1]
    L = p[10]+10*p[9]
    assert I == 64*q**3*J
    assert E+(8-4*q)*t == 1024*q**3*K
    assert L % 5 == 0
    u = -6*L//5-2496*q**3*J
    v = -6*(q-14)*L-24*q*p[9]+192*q**3*((759-65*q)*J+312*K)
    assert v == 5*(q-14)*u-24*q*p[9]-453*I+117*(E+(8-4*q)*t)//2
    return u, v


def small():
    X = orbit_table()
    for m, V in X.items():
        q = 1 << m
        out,_ = closed_sums(q,V)
        sig = {f:funcs(f,m) for f in V}
        tally = Counter()
        for f,g in combinations(V,2):
            if out[f][:12] != out[g][:12]:
                continue
            assert q >= 8
            u,v = prediction(m,sig[f],sig[g])
            assert (u,v) == tuple(out[f][i-3]-out[g][i-3] for i in (15,16))
            tally[(u==0, v==0)] += 1
        print("m",m,"orbits", len(V), "agreements (15,16) after 14", sorted(tally.items()))
        assert tally == (Counter({(False, False):28,(True,True):2}) if m==5 else Counter())


def independent(quick):
    # The signed coefficients depend on the orbit, and not on F or G.
    # The orbit sizes and signed counts are not needed for the line calculation.
    if not quick:
        o, e = StringIO(), StringIO()
        with redirect_stdout(o), redirect_stderr(e):
            emit(6,(F,G))
        for buf, name in [(o,"lift_types"),(e,"lift_sizes")]:
            assert [tuple(map(int,x.split())) for x in buf.getvalue().splitlines()] == data(name)
    rows, coeff = data("lift_types"), data("phase6")
    assert len(rows) == len(coeff) == 30
    by = Counter()
    nb = Counter()
    for (m,h,r,n,z),(p,k,s,*values) in zip(rows,coeff):
        assert (m,h,r) == (p,k,s) and 0 < abs(z) <= n
        assert m == 6 and h == r.bit_count() and r%2 == 0 and r.bit_length() <= 64
        assert len(values)==15 and reduce(xor,bits(r),0)==0
        for j,c in enumerate(values,3):
            by[h,j] += z*c
        nb[h] += 1
    assert nb == Counter({8:5,9:9,10:16})
    for h,nt,nz,W,nc,dt in data("lift_sizes"):
        assert nt >= nz >= nc == nb[h] and dt == 0
        assert 64*W == comb(63,h)+63*sum((-1)**a*comb(32,a)*comb(31,h-a) for a in range(h+1))
    assert all(c == 0 for (h,j),c in by.items() if j < 16 or j == 16 and h != 8)
    for h in (8,9,10):
        print("support",h,"differences from signed cycles", [by[h,j] for j in range(15,18)])
    return [sum(by[h,j] for h in (8,9,10)) for j in range(3,18)]


def sparse():
    # Exercise both high moments on supports of rank 8, 9, 10. The first
    # pair gives nonzero delta p9, the second changes only p10. Compare (29).
    for n in (9,10):
        m = n
        f = sum(1 << (1<<i) for i in range(n-1))+(1 << ((1<<(n-1))-1))
        g = sum(1 << (1<<i) for i in range(n))
        a,b = funcs(f,m),funcs(g,m)
        B = 2**8*factorial(9)*factorial(4)*(1<<m)
        u = B if n==9 else -2*B
        v = 5*((1<<m)-14)*u+(2*(1<<m)*B if n==9 else 0)
        assert (u,v) == prediction(m,a,b)
        print("Circuit size",n,"(29) and line formula",u,v)


def main():
    quick = "--quick" in sys.argv
    places()
    small()
    a,b = funcs(F,6,True),funcs(G,6,True)
    for f,x in [(F,a),(G,b)]:
        print(hex(f),bits(f),"Walsh histogram",sorted(Counter(x[0]).items()))
        print("negative lines through vertices",sorted(Counter(x[6]).items()))
        print("I E T222 J K",*x[1:6])
    assert a[0] == b[0] and a[1] == b[1] and a[3] == b[3]
    assert a[4]==b[4] and a[5]-b[5]==96
    d = 59904*64**3*96
    assert d == 1507533520896
    assert prediction(6,a,b) == (0,d)
    dy = independent(quick)
    assert dy == [0]*13+[d,-260455406764032]
    print("independent differences, lengths 3..17",dy)
    for h in [2,4,8]:
        rep = sum(1 << (64*i) for i in range(h))
        u,v = (funcs(x*rep,6+h.bit_length()-1) for x in (F,G))
        assert u[0] == v[0] and prediction(6+h.bit_length()-1,u,v) == (0,d*h**8)
        print("multiplicity", h, "first difference at 16", d*h**8)
    sparse()
    print("PASS")


if __name__ == "__main__":
    main()
