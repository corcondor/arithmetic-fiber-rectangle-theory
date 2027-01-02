"""Independent finite identity tests for odd_total.tex. Python 3.10+."""

from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, factorial, prod
from random import Random


def partitions(n, cap):
    if not n:
        yield ()
    for a in range(min(n, cap), 0, -1):
        for tail in partitions(n-a, a):
            yield (a,)+tail


def spectral(m, lam):
    return F(prod(2*j-i for i, row in enumerate(lam)
                  for j in range(row) if i+j), 2**(m-1)*factorial(m-1))


def alpha(q):
    return F(2*(q-2), q*(q-3))


def coeff(n, r):
    k = n-r
    rho = F(1, k-3)
    beta = F(k, (r+1)*(k-1))
    return 1-rho-beta*(1+rho)


def weight(n, r):
    return F(n, (n-r)*factorial(r))


def numbers():
    for m in range(2, 21):
        vals = {lam: spectral(m, lam) for lam in partitions(m, m)}
        assert vals.pop((m,)) == 1
        assert vals.pop((m-1, 1)) == -F(1, 2*m-2)
        rem = max(map(abs, vals.values()), default=0)
        assert rem <= F(1, 2*m-2)
        if m in (5, 6):
            assert rem == F(1, 2**(m-1))
            print("spectrum m", m, "remaining", " ".join(map(str, sorted(vals.values()))))
    for n in range(11, 202, 2):
        B = weight(n, 2)*coeff(n, 2)
        c = 1-alpha(n-1)
        x = n-15
        v = F(2*x**3+51*x**2+322*x+9, 6*(x+11)*(x+12)*(x+14))
        assert B*c+coeff(n, 0) == v
        assert (v > 0) == (n >= 15)
        assert all(coeff(n, r) >= 0 for r in range(2, n-4, 2))
        if n in (11, 13):
            t = weight(n, 4)*coeff(n, 4)/2
            h, rho, j = F(1, n-1), F(1, n-3), F(1, 21)
            assert 1 > rho > t+j >= F(1, 16)
            rd = weight(n, 2)-j-(1+10*h)*(rho-t-j)/alpha(n-1)
            rv = (B-2*j)*c-h*(1+rho)
            assert rd > 0 and rv > 0
            print(n, "extra", t+j-F(1, 16), "R_D", rd, "R_V", rv)
    print("partition products through m=20 and rational coefficients through n=201 OK")


def four():
    edges = list(combinations(range(4), 2))
    seen = 0
    for row in product((-1, 1), repeat=6):
        s = dict(zip(edges, row))
        bad = [a for a in range(4) if prod(s[e] for e in edges if a not in e) < 0]
        for z in product(range(-2, 3), repeat=4):
            assert sum(z[i]**2 for i in bad) <= sum(
                (z[i]-s[i, j]*z[j])**2 for i, j in edges)
            seen += 1
    print("four-point tests", seen)


def matchings(U):
    if not U:
        yield ()
        return
    x = U[0]
    for i, y in enumerate(U[1:], 1):
        for rest in matchings(U[1:i]+U[i+1:]):
            yield ((x, y),)+rest


def connected(M, N):
    mate = {a: b for x, y in M for a, b in ((x, y), (y, x))}
    other = {a: b for x, y in N for a, b in ((x, y), (y, x))}
    x = M[0][0]
    walk = {x}
    for _ in M:
        x = other[mate[x]]
        walk.add(x)
    return len(walk) == len(M) and x == M[0][0]


def size(n, k):
    return comb(n, k)*factorial(k-1)//2


def means_by_paths(s):
    # Derive every circle mean by signed path sums, anchoring at the least label.
    n = len(s)
    total = [0]*(n+1)
    for a in range(n-2):
        dp = [[0]*n for _ in range(1 << (n-1-a))]
        dp[0][a] = 1
        for mask, row in enumerate(dp):
            k = 1+mask.bit_count()
            for b, v in enumerate(row):
                if not v:
                    continue
                if k >= 3:
                    total[k] += v*s[a][b]
                for c in range(a+1, n):
                    bit = 1 << (c-a-1)
                    if not bit & mask:
                        dp[mask | bit][c] += v*s[b][c]
    return {k: F(total[k], 2*size(n, k)) for k in range(3, n+1)}


def direct_matching(s, mu):
    # Explicitly average over every ordered pair x,y and every neighbor N.
    n = len(s)
    q = n-1
    L = list(matchings(tuple(range(q))))
    pairs = [(i, j) for i, M in enumerate(L) for j, N in enumerate(L) if connected(M, N)]
    assert len(pairs) == len(L)*2**(q//2-1)*factorial(q//2-1)
    ev = od = tr = 0
    for x, y in permutations(range(n), 2):
        old = [v for v in range(n) if v != x]
        new = [x if v == y else v for v in old]

        def sign(M, vertices):
            return prod(s[vertices[i]][vertices[j]] for i, j in M)

        f = [sign(M, old) for M in L]
        h = [s[x][y]*sign(M, new) for M in L]
        ev += sum(f[i]*f[j] for i, j in pairs)
        od += sum(f[i]*h[j] for i, j in pairs)
        tr += sum(a*b for a, b in zip(f, h))
    assert F(ev, n*q*len(pairs)) == mu[q]
    assert F(od, n*q*len(pairs)) == mu[n]
    assert F(tr, n*q*len(L)) == mu[3]


def test(s):
    n = len(s)
    U = frozenset(range(n))
    mu = means_by_paths(s)
    d = 1-mu[3]
    if n <= 7:
        direct_matching(s, mu)

    @lru_cache(None)
    def G(A):
        if not A:
            return 1
        x = min(A)
        return sum(s[x][y]*G(A-{x, y}) for y in A-{x})

    # Unnormalized matching sums and counts keep the large loops integral.
    def count(q):
        return prod(range(1, q, 2))

    def V(q):
        return 1-F(sum(G(frozenset(A))**2 for A in combinations(U, q)),
                   comb(n, q)*count(q)**2)

    def constant(k):
        h = 0
        for A in combinations(U, k):
            R = frozenset(A)
            for x, y in combinations(A, 2):
                h += (G(R-{x})-s[x][y]*G(R-{y}))**2
        return F(h, 2*comb(n, k)*comb(k, 2)*count(k-1)**2)

    for r in range(0, n-4, 2):
        k = n-r
        q = k-1
        val = 1-mu[k]-F(k, (r+1)*q)*(1-mu[q])
        v = V(q)
        assert v >= V(q-2) >= (1-alpha(q))*v
        D = constant(k)
        assert 0 <= D <= d <= D+2*v
        assert val >= D+coeff(n, r)*v
    if n < 7:
        return
    q = n-1
    # Direct conditional differences for all choices of a,b in the old matching.
    sq = 0
    for x, y in permutations(U, 2):
        replace = lambda i: x if i == y else i
        for a, b in combinations(U-{x}, 2):
            i, j = replace(a), replace(b)
            left = s[a][b]*G(U-{x, a, b})
            right = s[x][y]*s[i][j]*G(U-{y, i, j})
            sq += (left-right)**2
    after = F(sq, 2*n*q*comb(q, 2)*count(q-2)**2)
    J = F(sum((1-s[x][y]*s[y][z]*s[z][x])*G(U-{x, y, z})**2
              for x, y, z in combinations(U, 3)), comb(n, 3)*count(n-3)**2)
    D = constant(n)
    Dp = constant(n-2)
    assert J <= 6*Dp
    assert after == (1-F(2, q))*Dp+F(2, q)*J
    assert D <= after <= (1+F(10, q))*Dp
    De = (after-D)/alpha(q)
    assert 0 <= De <= d-D
    if n in (11, 13):
        rho = F(1, n-3)
        a = (1+rho)/(n-1)
        top = 1-mu[n]-F(n, n-1)*(1-mu[n-1])
        assert top >= D-a*V(n-1)-rho*De-(d-D-De)/16
        rv = {11: F(1, 1568), 13: F(2423, 45360)}[n]
        first = sum((-1)**r*weight(n, r)*(1-mu[n-r]) for r in range(6))
        assert first >= rv*V(n-1)
    G.cache_clear()


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    numbers()
    four()
    rng = Random(302)
    for n, steps in [(5, 64), (7, 64), (9, 32), (11, 16), (13, 12)]:
        pairs = list(combinations(range(1, n), 2))
        masks = list(range(steps)) if n == 5 else [
            0, 1, (1 << len(pairs))-1, (1 << (n//2))-1,
            *(rng.getrandbits(len(pairs)) for _ in range(steps-4))]
        for mask in masks:
            s = [[1]*n for _ in range(n)]
            for j, (a, b) in enumerate(pairs):
                s[a][b] = s[b][a] = 1-2*((mask >> j) & 1)
            test(s)
        print("order", n, "cases", len(masks), "OK")
    print("all checks passed")


if __name__ == "__main__":
    main()
