"""Proof checks for bip_tours.tex. Standard Python 3.10+, assertions enabled.

Only the finite cases marked in the note depend on enumeration.
"""
from math import factorial, comb, prod
from itertools import permutations, combinations, combinations_with_replacement
from fractions import Fraction as Q
from collections import Counter
from random import Random


def parity(p):
    return (-1)**sum(p[i] > p[j] for i, j in combinations(range(len(p)), 2))


def group(m):
    a = list(permutations(range(m)))
    idx = {p: i for i, p in enumerate(a)}
    cyc = []
    for q in permutations(range(1, m)):
        p = (0,)+q
        c = [0]*m
        for j, u in enumerate(p):
            c[u] = p[(j+1) % m]
        cyc.append(c)
    masks = [sum(1 << idx[tuple(p[u] for u in c)] for c in cyc) for p in a]
    assert all(v.bit_count() == factorial(m-1) for v in masks)
    return a, masks


def col_actions(m):
    # Bit 0 is the first column, positive after switching at each row.
    # Store a row divided by 2 to discard this forced zero.
    full = (1 << m)-1
    for p in permutations(range(m)):
        a = []
        for t in range(1 << (m-1)):
            y = sum(1 << j for j, r in enumerate(p) if (2*t >> r) & 1)
            a.append((y ^ (full if y & 1 else 0)) >> 1)
        yield a


def finite(m):
    a, masks = group(m)
    actions = list(col_actions(m))
    sign = [parity(p) for p in a]
    def eval_row(x):
        r = (0,)+tuple(2*t for t in x)
        f = [sum((v >> i) & 1 for v, i in zip(r, p)) % 2 for p in a]
        det = abs(sum(e*(1-2*b) for e, b in zip(sign, f)))
        minus = sum(1 << j for j, b in enumerate(f) if b)
        bad = sum((minus & v).bit_count() for b, v in zip(f, masks) if not b)
        return det, bad
    if m == 6:
        table = combinations(range(1, 1 << (m-1)), m-1)
        count = comb(31, 5)
    else:
        table = combinations_with_replacement(range(1 << (m-1)), m-1)
        count = comb((1 << (m-1))+m-2, m-1)
    n = factorial(m)*factorial(m-1)//2
    covered, reps = set(), []
    for x in table:
        if x in covered:
            continue
        orbit = {tuple(sorted(h[r] for r in x)) for h in actions}
        covered.update(orbit)
        det, b = eval_row(x)
        reps.append((b, det, x, len(orbit)))
    assert len(covered) == sum(row[-1] for row in reps) == count
    print("m", m, "tables", count, "orbits", len(reps), "tours", n)
    for tag, obj in (("all listed", reps), ("invertible", [r for r in reps if r[1]])):
        best = max(r[0] for r in obj)
        top = [r for r in obj if r[0] == best]
        print(" ", tag, "best", best, "ratio", Q(best, n), "determinants",
              sorted({r[1] for r in top}), "orbit count", len(top), "examples", top[:4])

        if tag == "all listed":
            assert best == {3: 4, 4: 48, 5: 864, 6: 22272}[m]
            if m < 6:
                for _, det, x, _ in top:
                    M = (0,)+tuple(2*t for t in x)
                    if m == 4 and det:
                        assert all((u ^ v).bit_count() == 2 for u, v in combinations(M, 2))
                    else:
                        assert star(M, m, m)
            else:
                assert Q(best, n) < Q(3, 5)


def transpose(M, k, n):
    return tuple(sum(((x >> j) & 1) << i for i, x in enumerate(M)) for j in range(n))


def row_star(M, n):
    z = (1 << n)-1
    r = Counter(min(t, z ^ t) for t in M)
    if len(r) != 2 or min(r.values()) != 1:
        return False
    x, y = r
    return min((x ^ y).bit_count(), n-(x ^ y).bit_count()) == n//2


def star(M, k, n):
    return row_star(M, n) or row_star(transpose(M, k, n), k)


def ratios():
    # Rational constants used in the proof for unbounded m.
    d = lambda n: Q(n**(n//2), factorial(n))
    threshold = Q(8-4, 8*(8-3))
    assert d(4)*d(8) < 3*threshold/4
    assert Q(9, 9*5) < Q(8, 10)
    m = 63
    eta = Q(1, 10000)
    lim = (1+eta)/(1-Q(6, (m-2)*(m-3)))+Q(m*(m-1), 4**(m-1))
    assert lim < Q(1002, 1000)
    v = Q(983, 1000)
    assert 1-Q(1002, 1000*m)-(1+eta)/m**2 > v
    cell = Q(17, 1000)
    assert Q(1001, 1000)**2/((m-1)*v) < cell
    assert 2-Q(1002, 4000)*Q(m-4, m-3) < Q(1754, 1000)
    mass = Q(552, 1000)
    h = (Q(501, 1000)+Q(2506, 1000*m))/v+(Q(m, m-1)/v-1)/m
    assert h < mass
    dis = 1-mass-cell/mass-Q(6, m)
    cond = Q(1, 2)+Q(1, 2*(m-4))+4*cell
    assert dis > Q(321, 1000) and cond < Q(577, 1000)
    r = Q(m-3, m-1)*v*v*Q(321, 1000)/(4*Q(577, 1000))
    assert r*r > Q(1002, 1000*m)
    print("split contradiction, squared lower vs upper", r*r, Q(1002, 1000*m))

    def prime(p):
        return p >= 2 and all(p % x for x in range(2, int(p**0.5)+1))
    cases = [j for j in range(4, 64, 2) if not (prime(j-1) or prime(j//2))]
    assert cases == [16, 28, 36, 40, 50, 52, 56]
    print("finite complete-graph orders needing sporadic factorizations", cases)


def partitions(n, cap=None):
    if not n:
        yield ()
    else:
        for j in range(1, min(cap or n, n)+1):
            for w in partitions(n-j, j):
                yield (j,)+w


def characters():
    # det(I + x times the natural permutation), divided by 1+x.
    for n in range(2, 18):
        cnt = 0
        inner = [[0]*n for _ in range(n)]
        for w in partitions(n):
            count = factorial(n)//prod(k**j*factorial(j) for k, j in Counter(w).items())
            cnt += count
            h = [1]+[0]*n
            for j in w:
                for i in range(n, j-1, -1):
                    h[i] -= (-1)**j*h[i-j]
            for i in range(1, n+1):
                h[i] -= h[i-1]
            assert not h[n]
            assert sum((-1)**i*h[i] for i in range(n)) == (n if len(w) == 1 else 0)
            for i in range(n):
                for j in range(n):
                    inner[i][j] += count*h[i]*h[j]
        assert cnt == factorial(n)
        assert all(inner[i][j] == cnt*(i == j) for i in range(n) for j in range(n))
    print("exterior character Kronecker deltas and cycle kernel through m=17 OK")


def samples():
    # Exact checks for the sign kernel, first-level contrasts and cofactors.
    rng = Random(58131)
    for m in range(4, 8):
        perms, masks = group(m)
        n = len(perms)
        sig = [parity(p) for p in perms]
        for step in range(4):
            rows = ([0]*(m-1)+[(1 << (m//2))-1] if not step
                    else [rng.randrange(1 << m) for _ in range(m)])
            f = [(-1)**sum((x >> j) & 1 for x, j in zip(rows, p)) for p in perms]
            neg = sum(1 << i for i, b in enumerate(f) if b < 0)
            bad = sum((u & neg).bit_count() for u, b in zip(masks, f) if b > 0)
            mean = Q(n*factorial(m-1)-4*bad, n*factorial(m-1))
            if not step:
                assert mean == -Q(1, m if m % 2 else m-1)
            cf = Q(sum(f), n)
            gram = [[0]*m for _ in range(m)]
            for p, x in zip(perms, f):
                for i, j in enumerate(p):
                    gram[i][j] += x
            A = [[Q(m-1, m)*(Q(z, factorial(m-1))-cf) for z in row] for row in gram]
            var = sum(x*x for r in A for x in r)/(m-1)
            eps = 1-cf*cf-var
            assert sum((x-cf-sum(A[i][j] for i, j in enumerate(p)))**2
                       for x, p in zip(f, perms)) == eps*n
            amp = Q(sum(x*y for x, y in zip(f, sig)), n)
            if m % 2 == 0:
                mu = Q(1, m-1)
                nu = Q(1, comb(m-1, 2)) if m > 4 else Q()
                assert mean >= -mu+(1+mu)*cf**2+(mu-nu)*eps-(1-nu)*amp**2
            d = Counter()
            for p in perms:
                x = ((rows[0] ^ rows[1]) >> p[0]) ^ ((rows[0] ^ rows[1]) >> p[1])
                y = ((rows[2] ^ rows[3]) >> p[2]) ^ ((rows[2] ^ rows[3]) >> p[3])
                d[x & 1, y & 1] += 1
            assert Q(d[1, 1], n) <= eps
            if m % 2 == 0:
                t = m-4
                assert abs(amp) <= Q(d[1, 1], n)*Q(t**(t//2), factorial(t))
    print("tour averages, normalized cofactors, two-swap projections m=4..7 OK")


def split():
    # Check the block formulas without assuming that f nearly minimizes.
    rng = Random(420)
    for n in (5, 7, 9):
        a, b = n//2, n//2+1
        mat = [[rng.randrange(-4, 5) for y in range(n)] for i in range(n)]
        t = sum(map(sum, mat))
        A = [[n*n*mat[i][x]-n*sum(mat[i])-n*sum(r[x] for r in mat)+t
              for x in range(n)] for i in range(n)]
        H = sum(x*x for row in A for x in row)
        U = (1 << n)-1

        def delta(i, j, x, y):
            return (A[i][x]+A[j][y]-A[i][y]-A[j][x])**2

        def mask(S):
            return sum(1 << i for i in S)
        pairs = list(combinations(range(n), 2))
        weights = [(mask(ij), mask(xy), delta(*ij, *xy)) for ij in pairs for xy in pairs]
        W = sum(t for i, x, t in weights)
        assert W == n*n*H
        for cell in range(n):
            p = sum(w for i, j, w in weights if i >> cell & 1)
            assert Q(p, W) == Q(1, n)+Q(sum(k*k for k in A[cell]), H)
        dis = sum(w*t for i, j, w in weights for x, y, t in weights if not (i & x or j & y))
        sets = [mask(i) for i in combinations(range(n), a)]

        def block(i, j, r):
            C = [[A[k][l] for l in range(n) if j >> l & 1]
                 for k in range(n) if i >> k & 1]
            z = sum(x*x for row in C for x in row)
            h = sum(sum(row)**2 for row in C)+sum(sum(col)**2 for col in zip(*C))
            return r*r*z-r*h+sum(map(sum, C))**2
        xy = xyt = 0
        for i in sets:
            for j in sets:
                x, y = block(i, j, a), block(U ^ i, U ^ j, b)
                xy += x*y
                xyt += x*y*(b*b*(b-1)*x+a*a*(a-1)*y)
        c = a*a*(a-1)*b*b*(b-1)
        assert Q(xy, c*len(sets)**2) == Q((a-1)*(b-1)*dis, (n*(n-1)*(n-2)*(n-3))**2)
        upper = Q(1, 2)+Q(1, 2*(n-4))+4*Q(max(x*x for row in A for x in row), H)
        assert Q(xyt, c*xy) <= upper*H/(a-1)
    print("two independent half sets, weighted rectangles and split estimates m=5,7,9 OK")


def extensions():
    # Independently check the two small rectangular boundary cases. Any
    # subset on m rows and m columns must itself maximize.
    def extremal(M, m):
        return star(M, m, m) or (m == 4 and all((x ^ y).bit_count() == 2
                                                  for x, y in combinations(M, 2)))

    for m, r, s in ((3, 3, 4), (3, 3, 5), (3, 4, 4), (4, 4, 5)):
        ns = n = 0
        for t in combinations_with_replacement(range(1 << (s-1)), r-1):
            M = (0,)+tuple(2*x for x in t)
            n += 1
            good = True
            for rows in combinations(M, m):
                C = transpose(rows, m, s)
                if any(not extremal(x, m) for x in combinations(C, m)):
                    good = False
                    break
            if good:
                ns += 1
                if (r, s) == (3, 4):
                    assert row_star(M, s)
                elif (r, s) == (4, 4):
                    freq = Counter(M)
                    assert sorted(freq.values()) == [2, 2]
                    x, y = freq
                    assert (x ^ y).bit_count() == 2
        assert bool(ns) == (m == 3 and s == 4)
        print("half length", m, "sides", r, s, "saturated tables", ns, "of", n)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ratios()
    characters()
    for k in (3, 4, 5, 6):
        finite(k)
    extensions()
    split()
    samples()
