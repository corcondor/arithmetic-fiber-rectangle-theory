"""Digit matrices, a uniform rank bound, and all exceptional heights one and two.
Original questions by Yuta Shibahara (corcondor). Joint research with AI.
Use Python 3.10+ and python-flint with assertions enabled.
"""

from branches import Branch
from local import lift, exactcycle
from flint import nmod_poly


from flint import nmod_mat
from collections import Counter

p = 79
B = Branch(p)
t, P, Q = B.t, B.P, B.Q
cases = B.cycle(0, "seed")[0][1:]


def digit(C, d):
    a, b = C
    g, r = divmod(a * P ** (2 * p - 2 * d) * Q ** (2 * d), b)
    assert not r
    assert g.degree() < d + 7 * p
    return [int(g[j * p + d]) for j in range(7)]


M = [nmod_mat([digit((t**i, P**2), d) for i in range(7)], p) for d in range(p)]


def polysub(g, x, n):
    y = 0 * x
    for j in range(g.degree(), -1, -1):
        y = (y * x).truncate(n) + int(g[j])
    return y


def param(n):
    u = t
    k = 1
    a, b = P * P, Q * Q
    while k < n:
        k = min(n, 2 * k)
        y = (u * polysub(a, u, k) - t * polysub(b, u, k)).truncate(k)
        dy = polysub((t * a).derivative(), u, k) - t * polysub(b.derivative(), u, k)
        u = (u - y * dy.inverse_series_trunc(k)).truncate(k)
    assert (u * polysub(a, u, n) - t * polysub(b, u, n)).truncate(n) == 0
    return u


def pushforward(pair, u, n):
    a, b = pair
    return (
        polysub(a * B.A, u, n) * polysub(b * B.U, u, n).inverse_series_trunc(n)
    ).truncate(n)


def lifted():
    pp = p * p
    P, Q = [nmod_poly(list(map(int, z.coeffs())), pp) for z in (B.P, B.Q)]
    D = P * Q * nmod_poly([49, 28, 1], pp)

    def sec(g, d):
        return nmod_poly([int(g[j]) for j in range(d, len(g), p)], pp)

    def quot(a, b):
        z, r = divmod(a, b)
        assert not r
        return z

    def setup(pair):
        a, b = pair
        v = a * quot(D ** (6 * p), b)
        return 2 * D**6 * sec(v, 0) - sec(v * D ** (6 * p), 0), P * 0

    pow3, pow5 = D ** (3 * p), D ** (5 * p)
    A0 = D ** (3 * p - 12)
    L0 = D**6
    L1 = quot(D**2, Q**2) * P**2
    B0 = quot(D ** (2 * p), P ** (2 * p)) * Q ** (2 * p)
    mult = [quot(A0, P ** (2 * d)) * Q ** (2 * d) for d in range(p)]

    def step(pair, d):
        a, b = pair
        u = (a + b * d) * mult[d]
        v = u * B0
        w = (2 * D**3 * sec(u, d) - sec(u * pow3, d)) * L0
        z = (2 * D**5 * sec(v, d) - sec(v * pow5, d)) * L1
        assert all(int(x) % p == 0 for x in (z - w).coeffs())
        return w, z - w

    def read(pair, n):
        a, b = pair
        f = (Q * P.inverse_series_trunc(n)).truncate(n)
        f = (f * f).truncate(n)
        g = (D**12).inverse_series_trunc(n)
        row = []
        for i in range(n):
            row.append(int(((a + b * i) * g)[i]))
            g = (g * f).truncate(n)
        return row

    return setup, step, read


def testlift(rels, N):
    # h=2. First p zero digit is performed before setup, through log sections.
    setup, step, read = lifted()
    base = step(setup(rels[1]), 0)
    s = cases[1]
    test = B.extract(s, 2 * p)
    assert [x % p for x in read(base, 2 * p)] == test
    H = B.cycle(0, "kernel")[0][3]
    n = N * p
    sig = param(n)
    H = pushforward(H, sig, n)
    J = nmod_poly([int(H[i]) * pow(i, -1, p) % p if i % p else 0 for i in range(n)], p)
    recovered = {}
    missing = []
    stats = Counter()
    for d in range(1, p):
        v = digit(s, d)
        zero = [c for c in range(p) if not any((nmod_mat([v], p) * M[c]).tolist()[0])]
        if not zero:
            continue
        candidate = step(base, d)
        k = J * pushforward((nmod_poly(v, p), P**2), sig, n)
        for c in zero:
            row = read(step(candidate, c), N)
            assert all(not x % p for x in row)
            u = [(row[i] // p + 2 * d * d * int(k[c + i * p])) % p for i in range(N)]
            if any(u):
                recovered[c * p + d] = u
                stats[next(j for j, y in enumerate(u) if y)] += 1
            else:
                missing.append(c * p + d)
    print("recovered", len(recovered), stats, "missing", len(missing), missing[:50])
    return recovered, missing


def killed():
    pairs = [(i, j) for i in range(p) for j in range(p) if not (M[i] * M[j]).rank()]
    print("zero pairs", pairs)
    assert pairs == [(i, 70) for i in range(60, 79)]
    for ix, C in enumerate(cases):
        row = [d for d in range(1, p) if not any(digit(C, d))]
        print("first digit", ix, row)
        assert row == ([] if ix == 0 else [38, 78])


def family_counts(rv):
    n = 10 * p
    H = B.extract(B.cycle(0, "kernel")[0][2], n)
    U = [nmod_poly(B.extract((t**i, P**2), n), p) for i in range(7)]
    L = [H[j] if j % p else H[j // p] for j in range(n)]
    rank = Counter()
    A = [Counter(), Counter(), Counter()]
    bad = []
    late = []
    cache = set()
    for b in range(1, p):
        w = 2 * b * b % p
        E = [1]
        for j in range(1, n):
            E.append(
                w * sum(L[k] * E[j - k] for k in range(1, j + 1)) * pow(j, -1, p) % p
                if j % p
                else 0
            )
        a = nmod_poly(E, p)
        V = [u * a for u in U]
        S = digit(cases[0], b)
        v = digit(cases[1], b)
        II = nmod_mat([v], p)
        reach = [S] + [(II * M[j]).tolist()[0] for j in range(p)]
        ids = [i for i, st in enumerate(reach) if any(st)]
        vectors = nmod_mat([reach[i] for i in ids], p)
        for c in range(p):
            mat = [[int(z[c + i * p]) for z in V] for i in range(9)]
            if b <= 39:
                for i in range(7, 10):
                    if nmod_mat(mat[:i], p).rank() == 7:
                        rank[i] += 1
                        break
                else:
                    raise AssertionError((b, c))
            m = nmod_mat(mat, p)
            sample = vectors * m.transpose()
            for k, row in zip(ids, sample.tolist()):
                j = next(i for i, y in enumerate(row) if y)
                A[int(k > 0)][j] += 1
                if j > 1:
                    bad.append((b, k, c, j))
        for k, v in enumerate(reach):
            if any(v):
                continue
            assert k
            j = b + p * (k - 1)
            g = rv[j]
            cache.add(j)
            val = nmod_poly(g, p) * a
            for c in range(p):
                i = next((i for i in range(3) if int(val[c + i * p])), None)
                assert i is not None
                if i == 2:
                    late.append((b, k - 1, c))
                A[2][i] += 1
    assert cache == set(rv)
    print("ranks", rank)
    for j, stats in enumerate(A):
        print(j, stats, sum(stats.values()), sum(a * c for a, c in stats.items() if a))
    print("higher", len(bad), bad[:8])
    print("late", late)
    assert late == [(26, 73, 64), (78, 5, 20), (78, 48, 76), (78, 62, 39)]
    assert rank == {7: 3034, 8: 44, 9: 3}
    assert A == [
        {0: 6108, 1: 52, 2: 2},
        {0: 466470, 1: 5419, 2: 56, 3: 1},
        {0: 14667, 1: 181, 2: 4},
    ]
    return bad


def elimination(bad, rels):
    pp = p * p
    setup, step, read = lifted()
    base = step(setup(rels[1]), 0)
    ht = exactcycle(rels[0], p)[0][3]
    P0, Q0 = (nmod_poly(list(map(int, z.coeffs())), pp) for z in (B.P, B.Q))
    f = (Q0 * P0.inverse_series_trunc(p * p)).truncate(p * p)
    fp = ((f * f).truncate(p * p) ** p).truncate(p * p)
    g = (ht[0] * ht[1].inverse_series_trunc(p * p)).truncate(p * p)
    h = [int(g[0])]
    for i in range(1, p):
        g = (g * fp).truncate(p * p)
        h.append(int(g[i * p]))
    assert [x % p for x in h] == B.extract(B.cycle(0, "kernel")[0][2], p)
    n = p * p
    sig = param(n)
    H = pushforward(B.cycle(0, "kernel")[0][3], sig, n)
    J = nmod_poly([int(H[i]) * pow(i, -1, p) % p if i % p else 0 for i in range(n)], p)
    keep = []
    output = []
    r0 = {7: 43, 9: 63}
    for d, k, c, j in bad:
        if k == 0:
            assert r0[d] == c
            continue
        w = 2 * (d + (k - 1) * p) ** 2
        v = digit(cases[1], d)
        row = read(step(step(base, d), k - 1), c + 1)
        part = J * pushforward((nmod_poly(v, p), P**2), sig, n)
        V = [1]
        for i in range(1, c + 1):
            V.append(w * pow(i, -1, pp) * sum(h[i - r] * V[r] for r in range(i)) % pp)
        out = (
            sum(
                V[c - i] * (row[i] + w * p * int(part[i * p + k - 1]))
                for i in range(c + 1)
            )
            % pp
        )
        assert not out % p, (d, k, c, j, out)
        output.append(out // p)
        if not out:
            keep.append((d, k, c, j))
    print("lift c digits", output)
    print("higher surviving", keep)
    assert keep == [(49, 43, 48, 2), (61, 53, 65, 2)]
    assert len(output) == 57
    return keep


if __name__ == "__main__":
    assert __debug__
    killed()
    rels = lift(79, tau=0)
    rv, missing = testlift(rels, 3 * p)
    assert not missing and len(rv) == 188
    bad = family_counts(rv)
    elimination(bad, rels)
