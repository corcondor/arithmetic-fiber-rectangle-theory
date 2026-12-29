"""Checks for the K_4,n examples and exchange Hamiltonian, Python 3.10+."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, permutations
from math import comb, factorial, perm, prod
from random import Random

V = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
TYPES = [(1,)+v for v in V]+[(1,)+tuple(-x for x in v) for v in V]
PAIRS = ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2))


def gramdet4(m):
    G = [[corr(m, i, j) for j in range(4)] for i in range(4)]
    return sum((-1)**sum(p[i] > p[j] for i, j in combinations(range(4), 2))
               * prod(G[i][j] for i, j in enumerate(p))
               for p in permutations(range(4)))


def matrix(m):
    return tuple(tuple(v[i] for v, c in zip(TYPES, m) for _ in range(c)) for i in range(4))


def corr(m, i, j):
    return sum(v[i]*v[j]*c for v, c in zip(TYPES, m))


def invariants(m):
    assert len(m) == 8 and min(m) >= 0
    n = sum(m)
    h = sum(m[:4])-sum(m[4:])
    a, b, c = variables(m[:4])
    u, v, w = variables(m[4:])
    A = a*a+b*b+c*c+u*u+v*v+w*w
    B = a*b*c+u*v*w
    z = [a*a-u*u, b*b-v*v, c*c-w*w]
    W = sum((s-h)*(t-h) for s, t in combinations(z, 2))
    H = sum(z)
    nc = ((3*n*n-A)//2, 2*(n**3-3*n*n-B+A),
          (3*perm(n, 4)-W+12*B-10*A+18*n)//2)
    det_R = 2*sum(y*y for y in z)-H*H
    D = 3*n**4-12*n**3+6*n*n-2*(n*n-4*n+2)*A+det_R+2*W
    assert D >= 0 and D % 16 == 0
    R = [(corr(m, i, j), corr(m, k, l)) for i, j, k, l in PAIRS]
    assert H == sum(x*y for x, y in R)
    assert 2*A == sum(x*x+y*y for x, y in R)
    # Alternative evaluation by exact inclusion-exclusion of shared columns.
    d = sum((n*n-x*x)*(n*n-y*y)-4*(n**3-n*(x*x+y*y)+x*y*h)
            +2*(n*n-x*x-y*y+h*h) for x, y in R)
    assert d == D
    assert det_R == H*H-4*W-8*h*H+12*h*h
    return nc, D//16, det_R, tuple(sorted(abs(x) for row in R for x in row))


def variables(x):
    return tuple(sum(v[i]*c for v, c in zip(V, x)) for i in range(3))


def direct(S):
    # No row-sum or moment formulas in this computation.
    k, n = len(S), len(S[0])
    circles = []
    for d in range(2, k+1):
        bad = 0
        for rows in combinations(range(k), d):
            for tail in permutations(rows[1:]):
                I = rows[:1]+tail
                for J in permutations(range(n), d):
                    if J[0] > J[-1]:
                        continue
                    bad += prod(S[I[t]][j]*S[I[(t+1) % d]][j] for t, j in enumerate(J)) < 0
        circles.append(bad)
    B = [(1 << i)+(1 << j)+(1 << (k+a))+(1 << (k+b))
         for i, j in combinations(range(k), 2) for a, b in combinations(range(n), 2)
         if S[i][a]*S[i][b]*S[j][a]*S[j][b] < 0]
    assert circles[0] == len(B)
    return tuple(circles), sum((u & v) == 0 for u, v in combinations(B, 2))


def exchange(S, nc, pairs):
    # Use only amplitudes and row swaps to obtain both moments of Q.
    k, n = len(S), len(S[0])
    z = w = 0
    for J in permutations(range(n), k):
        f = prod(row[j] for row, j in zip(S, J))
        v = 0
        for a, b in combinations(range(k), 2):
            switched = list(J)
            switched[a], switched[b] = switched[b], switched[a]
            h = prod(row[j] for row, j in zip(S, switched))
            v += (f-h)//2
        z += f*v
        w += v*v
    L, M = Q(z, perm(n, k)), Q(w, perm(n, k))
    assert L == Q(2*nc[0], perm(n, 2))
    assert M == (2*k-3)*L-Q(3*nc[1], perm(n, 3))+Q(8*pairs, perm(n, 4))
    purity = Q(sum(sum(x*y for x, y in zip(a, b))**2 for a in S for b in S), k*k*n*n)
    assert 1-purity == Q(4*(n-1), k*k*n)*L
    return purity, L, L*L-M


def exhaust():
    for n in range(4, 9):
        val = defaultdict(set)
        tot = 0
        for w in combinations_with_replacement(range(8), n):
            m = tuple(w.count(i) for i in range(8))
            nc, d, det_R, _ = invariants(m)
            det = gramdet4(m)
            assert det == 4*nc[2]+16*d-4*(n-3)*nc[1]
            val[nc].add(d)
            tot += 1
        assert tot == comb(n+7, 7)
        splits = sum(len(a) > 1 for a in val.values())
        assert splits == int(n == 8)
        assert len(val) == (10, 17, 35, 54, 93)[n-4]
        print("n", n, "tables", tot, "NCV", len(val), "split vectors", splits)
        if n == 8:
            for z, a in sorted(val.items()):
                if len(a) > 1:
                    print(" ", z, "pair counts", sorted(a))


def examples():
    S = (2, 1, 1, 0, 2, 1, 1, 0)
    T = (2, 2, 0, 0, 1, 1, 1, 1)
    coeff = []
    for m in (S, T):
        mat = matrix(m)
        nc, d, det_R, gram = invariants(m)
        assert direct(mat) == (nc, d)
        assert nc == (88, 672, 2512)
        out = exchange(mat, nc, d)
        print("K4,8", m, "NCV", nc, "pairs", d, "det R", det_R, "det Gram", gramdet4(m), "abs Gram", gram)
        for row in mat:
            print("".join("+" if x > 0 else "-" for x in row))
        print("purity, first, second", *map(str, out))
        coeff.append(out)
    assert coeff[0][:2] == coeff[1][:2] == (Q(5, 16), Q(22, 7))
    assert coeff[0][2]-coeff[1][2] == Q(8, 105)
    for a in range(1, 20):
        for b in range(12):
            x, y = [invariants(tuple(a*c+b for c in m)) for m in (S, T)]
            assert x[0] == y[0] and y[1]-x[1] == 16*a**4
    rng = Random(74022)
    for k, n in ((4, 4), (4, 5), (4, 6), (5, 5), (5, 6), (6, 6)):
        for _ in range(2):
            mat = [[rng.choice((-1, 1)) for _ in range(n)] for _ in range(k)]
            nc, p = direct(mat)
            exchange(mat, nc, p)
            if k == 4:
                cols = [tuple(row[j]*mat[0][j] for row in mat) for j in range(n)]
                m = [cols.count(c) for c in TYPES]
                assert invariants(m)[:2] == (nc, p)
    print("independent path and swap checks through K6,6 OK")


def inverse(X, t):
    z = tuple(X+sum(a*b for a, b in zip(row, t)) for row in V)
    assert all(w >= 0 and w % 4 == 0 for w in z)
    return tuple(w//4 for w in z)


def families():
    for p in (3, 5, 7, 11, 13, 17, 19, 23):
        s = sum((a*a+b*b+2*c*c+2) % p == 0
                for a in range(p) for b in range(p) for c in range(p))
        assert s == p*p+p
    for n in (64, 100, 256, 516, 1024, 2048):
        L = n//20
        eps = n//2 % 4
        profile = defaultdict(set)
        points = Counter()
        for a in range(1, L+1):
            for b in range(1, a):
                for c in range(1, L+1):
                    v, w, z = 4*a+eps, 4*b+eps, 4*c
                    u = v*v+w*w+2*z*z
                    profile[u].add(v*v-w*w)
                    points[u] += 1
        u = max(profile, key=lambda x: (len(profile[x]), -x))
        out = set()
        for a in range(1, L+1):
            for b in range(1, a):
                v, w = 4*a+eps, 4*b+eps
                for c in range(1, L+1):
                    z = 4*c
                    if v*v+w*w+2*z*z != u:
                        continue
                    m = inverse(n//2, (v, z, 0))+inverse(n//2, (w, z, 0))
                    nc, d, det_R, gram = invariants(m)
                    assert det_R == (v*v-w*w)**2
                    out.add((nc, d))
        assert len({x for x, _ in out}) == 1
        assert len(out) == len(profile[u])
        print("box n", n, "A", u, "triples", points[u], "distinct pair counts", len(out))
    for n in range(40, 201, 4):
        X = 4*((n//2)//4)
        rows = []
        for z in ((3, 0, 0), (2, 2, 1)):
            t = tuple(4*x for x in z)
            rows.append(invariants(inverse(X, t)+inverse(n-X, [-x for x in t])))
        assert rows[0][:3] == rows[1][:3] and rows[0][3] != rows[1][3]
        if n == 40:
            print("K4,40 indistinguishable by class sums", *rows)
    print("local densities, scaling and invisible family OK")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    exhaust()
    examples()
    families()
