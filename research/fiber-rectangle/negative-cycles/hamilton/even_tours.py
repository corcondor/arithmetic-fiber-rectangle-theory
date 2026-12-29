"""Checks for even_tours.tex. Python 3.10+, standard library.

The general proof uses published theorems. The finite computations below are
independent checks, including the extension test at lengths 6 and 8.
"""

from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations
from math import comb, factorial, prod
from random import Random

from odd_identity import matchings, alpha, partitions, spectral, means_by_paths
from odd_small import extend


def check_bounds():
    # The small-order one-factorization input is cited from Pike, pp. 1-2.
    def prime(m):
        return m >= 2 and all(m % i for i in range(2, m))
    extra = [n for n in range(4, 64, 2) if not (prime(n//2) or prime(n-1))]
    assert extra == [16, 28, 36, 40, 50, 52, 56]
    print("orders outside the two prime constructions below 64", *extra)
    for m in range(2, 21):
        w = [spectral(m, t) for t in partitions(m, m) if t not in ((m,), (m-1, 1))]
        if m >= 3:
            assert min(w) > -F(1, 2*m-2)
        if m >= 5:
            assert max(map(abs, w)) <= F(1, 4*m-4)
        if m >= 7:
            assert max(map(abs, w)) <= F(2, (2*m-2)*(2*m-4))
    u = F(39, 50)
    bounds = [F(33, 63)*F(77, 100)**(r-1) +
              F(32, 63)*F(33, 62)**(8 if r == 2 else 6) + u**(31-r)
              for r in (2, 3)] + [u**4+u**16]
    assert max(bounds) < F(41, 100)
    print("coherence upper bounds in millionths", *[int(b*10**6)+1 for b in bounds])
    t = (1-F(4, 63**2))*F(63, 64)*(1-F(2, 30*62))
    assert t > F(982, 1000)
    K = F(31, 4)*(F(982, 1000)-1+(1-2*F(41, 100))*F(7, 8))
    assert K == F(8649, 8000)
    margin = F(29, 30)*K-F(64, 63)
    assert margin > F(1, 40)
    print("variance sum at least", t, "coefficient", K, "margin", margin)
    for n in range(10, 1002, 2):
        a, b = n//4*2, n-n//4*2
        assert 4 <= a <= b <= a+2
        assert 2*F(comb(n-8, a-4), comb(n, a)) >= F(1, 128)
        assert F(4*(b-2), (b-1)**2) >= F(6, n)
        if n < 64:
            continue
        for s in (a, b):
            assert F((s-1)*(s-2), (n-1)*(n-2)) >= F(22, 100)
            assert F((s-1)*(s-2), (n-2)*(n-3)) >= F(23, 100)
            assert F(n-s, n-1) <= F(33, 63)
            assert F(s-1, n-1) <= F(32, 63)
            assert F(n-s, n-2) <= F(33, 62)
            assert F(4*(s-2), (s-1)**2) >= F(31, 4*n)
    print("rational bounds through 1000 and partition products through m=20 OK")


def signs(n, edges):
    s = [[1]*n for _ in range(n)]
    for a, b in edges:
        s[a][b] = s[b][a] = -1
    return s


def normalize(s, scale=1):
    return tuple(scale*s[0][i]*s[i][j]*s[0][j]
                 for i, j in combinations(range(1, len(s)), 2))


def special(n):
    expected = {}
    for a in range(n):
        for size in range(n//2):
            for row in combinations([i for i in range(n) if i != a], size):
                s = signs(n, ((a, i) for i in row))
                for eps in (-1, 1):
                    expected[normalize(s, eps)] = abs(n-1-2*size) == 1
    for tri in combinations(range(n), 3):
        s = signs(n, combinations(tri, 2))
        for eps in (-1, 1):
            expected[normalize(s, eps)] = abs(n-1-6) == 1
    return expected


@lru_cache(None)
def pairing(n):
    # Split each undirected tour into the two alternating matchings.
    L = list(matchings(tuple(range(n))))
    idx = {M: i for i, M in enumerate(L)}
    neighbors = [[] for _ in L]

    def key(order):
        return tuple(sorted((min(a, b), max(a, b))
                            for a, b in zip(order[::2], order[1::2])))

    for row in permutations(range(1, n)):
        if row[0] > row[-1]:
            continue
        i, j = idx[key((0,)+row)], idx[key(row+(0,))]
        neighbors[i].append(j)
        neighbors[j].append(i)
    degree = 2**(n//2-1)*factorial(n//2-1)
    assert all(len(q) == len(set(q)) == degree for q in neighbors)
    return L, neighbors, degree


def variances(s):
    n = len(s)
    full = (1 << n)-1

    @lru_cache(None)
    def mean(mask):
        if not mask:
            return F(1)
        a = mask & -mask
        rest = mask ^ a
        z = 0
        for b in range(n):
            if rest >> b & 1:
                z += s[a.bit_length()-1][b]*mean(rest ^ (1 << b))
        return z/rest.bit_count()

    def var(mask):
        return 1-mean(mask)**2

    def check(k):
        vals = []
        both = 0
        for A in combinations(range(n), k):
            mask = sum(1 << v for v in A)
            v = var(mask)
            if v:
                assert v >= F(4*(k-2), (k-1)**2)
            vals.append(v)
            both += v*var(full ^ mask)
        return sum(vals)/len(vals), both/len(vals)

    V = var(full)
    u, _ = check(n-2)
    W = V-(V-u)/alpha(n)
    if n >= 8:
        t, cross = check(n//4*2)
        assert W >= cross
    mean.cache_clear()
    return V, W


def one(s, expected=None, compare=False):
    n = len(s)
    L, neighbors, D = pairing(n)
    f = [prod(s[a][b] for a, b in M) for M in L]
    pf = [sum(f[j] for j in row) for row in neighbors]
    mu = F(sum(x*y for x, y in zip(f, pf)), D*len(L))
    nu = F(sum(x*x for x in pf), D*D*len(L))
    rho = F(1, n-2)
    target = -F(1, n-1)
    e2 = mu*mu-nu
    delta = rho+(1-rho)*mu-mu*mu+e2
    assert mu >= target and delta >= 0
    V, W = variances(s)
    assert V == 1-F(sum(f), len(f))**2
    assert (W == 0) == (delta == 0)
    if n >= 10 and W:
        assert delta >= F(1, 8*n**3)
    if mu == target:
        assert e2 == -F(n, (n-2)*(n-1)**2)
    if expected is not None:
        k = normalize(s)
        assert (mu == target) == expected.get(k, False)
        assert (delta == 0) == (k in expected)
    if compare:
        assert means_by_paths(s)[n] == mu
    return mu == target, delta == 0, mu, e2, delta


def extend_extremizers():
    # For lengths 6 and 8 this is a second check of the deletion proof.
    for k, triangle in ((4, False), (6, False), (6, True), (8, False), (8, True)):
        old = list(combinations(range(3), 2)) if triangle else [(0, i) for i in range(1, k//2)]
        good = []
        for row in range(1 << (k-1)):
            new = [(k, i) for i in range(k-1) if row >> i & 1]
            s = signs(k+1, old+new)
            if means_by_paths(s)[k] == -F(1, k-1):
                good.append(row)
        print("extend", k, "triangle" if triangle else "star",
              "rows", 1 << (k-1), "hits", len(good))
        assert (k == 4) == bool(good)
    for n in (5, 6):
        s = signs(n, ((i, (i+1) % 5) for i in range(5)))
        assert means_by_paths(s)[4] == -F(1, 3)


def examples():
    graphs = {()}
    for r in range(7):
        graphs = extend(graphs, r)
        n = r+2
        if n not in (4, 6, 8):
            continue
        expected = special(n)
        hits = zeros = 0
        for j, g in enumerate(sorted(graphs)):
            s = signs(n, ((i+1, k+1) for i, k in combinations(range(n-1), 2)
                          if g[i] >> k & 1))
            hit, zero, *_ = one(s, expected, j % 97 == 0)
            hits += int(hit)
            zeros += int(zero)
        print("order", n, "anchored ordinary graphs", len(graphs),
              "maximum hits", hits, "zero residual hits", zeros)
    n = 10
    sets = [[(0, i) for i in range(1, n//2)], list(combinations(range(3), 2)),
            [(0, 1), (2, 3)]]
    rng = Random(722)
    sets.extend([e for e in combinations(range(n), 2) if rng.randrange(2)] for _ in range(4))
    for i, edges in enumerate(sets):
        hit, zero, mu, e2, delta = one(signs(n, edges), compare=True)
        assert hit == (i == 0) and zero == (i < 2)
        print("order 10 example", i, "first", mu, "second", e2, "residual", delta)
        if i == 2:
            assert delta <= F(27, (n-1)*(n-2)*(n-3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_bounds()
    extend_extremizers()
    examples()
