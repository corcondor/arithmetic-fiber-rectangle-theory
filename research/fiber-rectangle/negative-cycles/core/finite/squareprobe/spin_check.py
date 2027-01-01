"""Finite spin and moment checks. Python 3.10+, standard library.

h=6 exercises the complete parity table and all spin signs in (8).
No asymptotic or Lie statement is inferred from a finite value.
The larger-depth checks use coefficient identities and grid_check.py.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import comb, factorial, prod

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def distribution(n, c):
    """Probability of a given mask with l plus signs, by polynomial expansion."""
    def p(l):
        return sum(comb(l, i)*comb(n-l, j)*(-1)**j*Q(c)**(i+j)*2
                   / ((i+j+1)*(i+j+2)) for i in range(l+1) for j in range(n-l+1))/2**n
    probs = [p(i) for i in range(n+1)]
    assert all(p > 0 for p in probs) and sum(comb(n, i)*x for i, x in enumerate(probs)) == 1
    # All products of r distinct signs have these expectations.
    for r in range(n+1):
        mu = sum((-1)**(r-j)*comb(r, j)*comb(n-r, i)*probs[i+j]
                 for j in range(r+1) for i in range(n-r+1))
        assert mu == Q(2, (r+1)*(r+2))*c**r
    return probs


def finite():
    m, k, h = 1, 2, 6
    # Here m=1 is only a small finite test of the construction.
    N = 2**(h-1)+4*k+3
    assert N == 43
    signs = (-1, 1)
    masks = list(product(signs, repeat=k))
    all_w = list(product(signs, repeat=h))
    stable = [w for w in all_w if sum(w) == 0]
    parity = [w for w in all_w if prod(w) == -1]
    parity.append((-1,)*h)
    buckets = tuple(range(-h, h+1, 2))

    @cache
    def path(rem):
        count = sum(rem)
        if not count:
            return Q(1)
        t = N-count
        # Partition by the next flip, then include this intermediate cost.
        g = sum(v*path(rem[:i]+(v-1,)+rem[i+1:]) for i, v in enumerate(rem) if v)/count
        if not t:
            return g
        b = t*(N-t)
        cost = b-sum(u*v for u, v in zip(buckets, rem))
        assert cost > 0
        return g*b/cost

    def dot(s, col):
        return sum(a*b for a, b in zip(s, col))

    accum = Counter()
    # Separately test (4) exactly at rational exp(-X_j/N).
    R = [Q(i+2, i+1) for i in range(4*k+2)]
    wsum = Counter()
    for rho in product(masks, repeat=2):
        ell = tuple(sum(r[j] == 1 for r in rho) for j in range(k))
        for w in all_w:
            rows = []
            for i in range(h):
                if i < 2*k:
                    row = [1, -1]*(2*k+1)
                    row[4*(i//2):4*(i//2)+2] = (w[i], -w[i])
                else:
                    row = []
                    for j in range(k):
                        a = w[i]*rho[i-2*k][j]
                        row += [a, a, -a, -a]
                    row += [w[i], -w[i]]
                assert sum(row) == 0
                rows.append(row)
            cols = list(zip(*rows))
            J = (-1)**(h//2)
            for j in range(k+1):
                v = cols[4*j if j < k else -2]
                J *= v[2*j]*v[2*j+1]
            assert J == (-1)**(h//2)*prod(w)
            table = parity+cols
            assert len(table) == N and all(sum(r) == -1 for r in zip(*table))
            for s in stable:
                hist = Counter(dot(s, v) for v in table)
                assert sum(q*u for q, u in hist.items()) == 0
                accum[ell, tuple(hist[b] for b in buckets)] += J
            wsum[ell] += J*prod(x**dot(stable[0], v) for x, v in zip(R, cols))

    def sh(x):
        return (x-1/x)/2

    A = [R[4*j]/R[4*j+1] for j in range(k)]
    B = [R[4*j]*R[4*j+1]/(R[4*j+2]*R[4*j+3]) for j in range(k)]
    D = R[-2]/R[-1]
    R0 = prod((R[j]/R[j+1])**stable[0][i] for i in range(2*k)
              for j in range(0, len(R), 2) if j != 4*(i//2))
    for c in [(0, 0), (1, 0), (1, 1), (Q(1, 3), Q(-2, 5))]:
        z = [distribution(2*m, v) for v in c]
        pr = lambda ell: prod(p[j] for p, j in zip(z, ell))
        direct = sum(v*pr(ell) for ell, v in wsum.items())/2**h
        square = sum(sh(D*prod(b**r for b, r in zip(B, mask)))*
                     sh(D*prod(b**r for b, r in zip(B, other)))*
                     pr(tuple((i+j+2)//2 for i, j in zip(mask, other)))
                     for mask, other in product(masks, repeat=2))
        assert direct == R0*prod(sh(x)**2 for x in A)*square > 0
        total = sum(count*pr(ell)*path(hist) for (ell, hist), count in accum.items() if count)
        total /= len(stable)*2**h
        assert total > 0
        print("N", N, "c", *c, "exactly positive", format(float(total), ".12g"),
              "square passed")
    print("tables", len(all_w)*len(masks)**2, "balanced spins", len(stable),
          "path states", path.cache_info().currsize)


def check_support():
    # Expand (5), apply only the restriction to k labels, recover the
    # full surviving polynomial including the terms with odd exponents.
    for m in (1, 2, 3):
        k = m+1
        n = 4*k+2
        u = tuple(Q((-1)**j, j+1) for j in range(k))
        v = [x*d for x in u for d in (1, 1, -1, -1)]+[1, -1]
        inp = [[(4*j, 1), (4*j+1, -1)] for j in range(k) for _ in range(2)]
        inp += [list(enumerate(v))]*(2*m)
        buckets = Counter({(0,)*n:1})
        for supp in inp:
            nxt = Counter()
            for a, coeff in buckets.items():
                for i, x in supp:
                    idx = a[:i]+(a[i]+1,)+a[i+1:]
                    if sum(t > 0 for t in idx) <= k:
                        nxt[idx] += coeff*x
            buckets = nxt
        got = Counter()
        for key, count in buckets.items():
            assert all(t >= 2 for t in key if t)
            alpha = tuple(key[4*j]+key[4*j+1] for j in range(k))
            assert min(alpha) >= 2 and sum(alpha) == 4*m+2
            got[alpha] += count
        assert len(got) == comb(2*m+k-1, k-1)
        for alpha, y in got.items():
            assert y == 2**k*factorial(2*m)*prod(x**(a-2)/factorial(a-2)
                                               for x, a in zip(u, alpha))
        print("m", m, "monomials", len(got), "surviving multiplicity", 2**k)


if __name__ == "__main__":
    finite()
    check_support()
    for m in (2, 3, 4, 7, 10):
        for x in [-1, Q(1, 3), 0, 1]:
            distribution(2*m, x)
    print("mask probabilities and all subset moments through 20 signs passed")
    print("PASS")
