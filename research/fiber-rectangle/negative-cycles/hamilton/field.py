"""Perturbative reconstruction for monochromatic cycle families.

All coefficient calculations are integer or rational. No external packages.
Run from this directory with python -B field.py.
"""
from collections import Counter
from fractions import Fraction
from itertools import permutations
from math import comb, factorial
import json

from phases import basis, cycles
from bias import span, columns


def orthogonal(rows, m):
    rows = list(rows)
    pivots = []
    for k in range(m):
        i = len(pivots)
        pos = next((j for j in range(i, len(rows)) if rows[j] >> k & 1), None)
        if pos is None:
            continue
        rows[i], rows[pos] = rows[pos], rows[i]
        for j in range(len(rows)):
            if i != j and rows[j] >> k & 1:
                rows[j] ^= rows[i]
        pivots.append(k)
    assert len(pivots) == len(rows)
    free = [k for k in range(m) if k not in pivots]
    return [1 << k | sum(((r >> k) & 1) << p for p, r in zip(pivots, rows))
            for k in free]


def walsh_energy(m, words, y):
    # Solve (1-E-g*d) psi(d) = 1 with mean(psi) = 1 in the Walsh sector.
    ns = Counter(m-2*(z ^ y).bit_count() for z in words)
    h = len(words)
    psi = {d: [1] for d in ns}
    energy = [0]
    for k in range(1, m+1):
        numer = -sum(n*d*psi[d][-1] for d, n in ns.items())
        assert numer % h == 0
        energy.append(numer // h)
        for d in ns:
            f = psi[d]
            f.append(d*f[-1]+sum(energy[j]*f[k-j] for j in range(1, k+1)))
        assert sum(n*psi[d][-1] for d, n in ns.items()) == 0
    return energy


def reconstruct(energy, m):
    # Invert the energy series first to moments, then to signed counts.
    assert len(energy) == m+1
    u = [1]
    for i in range(1, m+1):
        u.append(sum(energy[j]*u[i-j] for j in range(1, i+1)))
    powers = [u]
    for a in range(m):
        last = powers[-1]
        powers.append([sum(last[i]*u[k-i] for i in range(k+1)) for k in range(m+1)])
    moments = [1]
    for k in range(1, m+1):
        moments.append(-sum(moments[i]*powers[i][k-i] for i in range(k)))
    walk = [1] + [0]*(m+1)
    answer = []
    for k, moment in enumerate(moments):
        assert walk[k] == factorial(k)
        s = moment - sum(n*w for n, w in zip(answer, walk))
        assert s % walk[k] == 0
        answer.append(s//walk[k])
        walk = [i*walk[i-1]+(m-i)*walk[i+1] for i in range(m+1)] + [0]
    return answer


def sign(y, z):
    return 1-2*((y & z).bit_count() & 1)


def block_energy(rows, m, y, steps, flat):
    # A second computation in the basis of comparison outcomes.
    n = 1 << len(rows)
    moves = Counter()
    for e, v in enumerate(columns(m, rows)):
        moves[v] += sign(y, 1 << e)
    psi = [[int(j == 0) for j in range(n)]]
    E = [0]
    for k in range(1, steps+1):
        prev = psi[-1]
        A = [sum(w*prev[j ^ v] for v, w in moves.items()) for j in range(n)]
        E.append(-A[0])
        nxt = [0]
        for j in range(1, n):
            z = A[j] + sum(E[i]*psi[k-i][j] for i in range(1, k))
            nxt.append(z if flat else Fraction(z, j.bit_count()))
        psi.append(nxt)
    return E


def coefficient_for_check_penalty(rows, m, y, words, d):
    # Count orders of the flips, including intermediate energy denominators.
    col = columns(m, rows)
    total = Fraction(0)
    for word in words:
        if word.bit_count() != d or sign(y, word) == 1:
            continue
        for order in permutations(i for i in range(m) if word >> i & 1):
            z, den = 0, 1
            for i in order[:-1]:
                z ^= col[i]
                assert z
                den *= z.bit_count()
            total += Fraction(2, den)
    return total


def direct_cut(n, edges):
    # Distinct cuts: fix vertex 0 on the first side.
    cuts = Counter(sum(1 for a, b in edges if (u >> a ^ u >> b) & 1)
                   for u in range(0, 1 << n, 2))
    best = max(cuts)
    return len(edges)-best, cuts[best]


def check(g, case):
    edges = [tuple(map(int, s)) for s in g["edges"]]
    m, n = len(edges), g["n"]
    cl = {}
    for L, z in cycles(n, edges):
        cl.setdefault(L, []).append(z)
    audited = Counter()
    for L, cs in sorted(cl.items()):
        a = cs[0]
        rows = basis([c ^ a for c in cs])
        W = span(rows)
        K = span(orthogonal(rows, m))
        assert len(W)*len(K) == 1 << m
        assert all(not ((x & r).bit_count() & 1) for x in K for r in rows)
        # Direct counts by weight, split by the common sign.
        plus, minus = Counter(), Counter()
        for x in K:
            (plus if sign(x, a) == 1 else minus)[x.bit_count()] += 1
        E0 = walsh_energy(m, W, 0)
        A0 = reconstruct(E0, m)
        assert A0 == [plus[i]+minus[i] for i in range(m+1)]
        if len(rows) <= 8:
            assert block_energy(rows, m, 0, m, True) == E0
        for y in sorted({a, 1, min(cs), *([cl[3][0]] if 3 in cl else [])}):
            Ey = walsh_energy(m, W, y)
            Ay = reconstruct(Ey, m)
            direct = Counter()
            for x in K:
                direct[x.bit_count()] += sign(y, x)
            assert Ay == [direct[i] for i in range(m+1)]
            if y == a:
                assert Ay == [plus[i]-minus[i] for i in range(m+1)]
            d = next((i for i in range(1, m+1) if Ay[i] != A0[i]), None)
            if d is None:
                assert E0 == Ey and y in W
            else:
                assert E0[:d] == Ey[:d]
                assert Ey[d] - E0[d] == factorial(d)*(A0[d]-Ay[d])
                if len(rows) <= 8 and d <= 5:
                    B = block_energy(rows, m, y, d, False)
                    Z = block_energy(rows, m, 0, d, False)
                    assert B[:d] == Z[:d]
                    assert B[d]-Z[d] == coefficient_for_check_penalty(rows, m, y, K, d)
                    audited["nonflat"] += 1
            audited["sectors"] += 1
        if len(cl.get(3, [])) and len(rows) == m-n:
            Y = cl[3][0]
            E = walsh_energy(m, W, Y)
            d, multiplicity = direct_cut(n, edges)
            assert E0[:d] == E[:d] and E[d]-E0[d] == 2*factorial(d)*multiplicity
            audited["maxcut"] += 1
        if L == n:
            print("example", case, "tours", len(cs), "m", m, "rank", len(rows),
                  "gauge sectors", 1 << (m-n+1-len(rows)),
                  "all+ and all- counts", sum(plus.values()), sum(minus.values()),
                  "first all- weight", min(minus, default=None),
                  "A0[1:4]", A0[1:4])
            if case == 1:
                diffs = []
                for y in (cl[3][0], cl[3][1], cl[3][0] ^ cl[3][1]):
                    diffs.append(walsh_energy(m, W, y)[2]-E0[2])
                print("prism gauge splittings at order two", diffs)
                assert diffs == [24, 24, 24]
            if case in (5, 6, 7, 8):
                d, num = direct_cut(n, edges)
                print("clique", n, "frustration", d, "maximum cuts", num,
                      "splitting", 2*factorial(d)*num)
                assert d == m-n*n//4 and num == comb(n, n//2)//(1+(n%2 == 0))
        audited["lengths"] += 1
    return audited


if __name__ == "__main__":
    assert __debug__
    counts = Counter()
    with open("examples.json", encoding="utf-8") as f:
        for i, g in enumerate(json.load(f), 1):
            counts.update(check(g, i))
    assert counts["lengths"] == 49
    print(sorted(counts.items()))
    print("PASS")
