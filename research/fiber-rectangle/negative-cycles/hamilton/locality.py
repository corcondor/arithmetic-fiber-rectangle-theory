"""Exact local checks, field series and sector ranks. Python 3.10+, no packages.
Use this directory as the working directory. imports are from the same folder.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import factorial, prod
from phases import basis, cycles
from bias import span
from field import block_energy, coefficient_for_check_penalty


def parity(x):
    return x.bit_count() & 1


def original_basis(rows):
    # Keep the original supports. Substituting their eliminated versions
    # would change the penalty counting the violated parity checks.
    keep, piv = [], {}
    for w in rows:
        x = w
        while x:
            k = x & -x
            if k in piv:
                x ^= piv[k]
            else:
                piv[k] = x
                keep.append(w)
                break
    return keep


def clique(n):
    return list(combinations(range(n), 2))


def split(n):
    a = (n+1)//3
    assert 2*a < n
    return [(u, v) for u, v in clique(n)
            if (u < a and v < a) or (a <= u < v < 2*a) or (u < 2*a <= v)]


def double_star(t):
    k = 2*t+1
    return sorted([(u,v) for u in range(k+1) for v in range(k+1, 2*k+1)]
                  + [(0, 1)] + [(int(x >= t+2), x) for x in range(2, k+1)])


def masks(n, edges):
    whole = (1 << len(edges))-1
    stars = [sum(1 << i for i, e in enumerate(edges) if v in e)
             for v in range(n)]
    assert 2*min(x.bit_count() for x in stars) > n
    cuts = span(stars[:-1])
    assert len(set(cuts)) == 1 << (n-1) and whole not in cuts
    words = cuts+[whole ^ x for x in cuts]
    return stars, words, min(x.bit_count() for x in words[len(cuts):])


def orders(n, words):
    by_weight = defaultdict(list)
    for z in words:
        by_weight[z.bit_count()].append(z)
    out = {}
    rows = []
    prev = 1 << n
    for w in sorted(by_weight):
        if not w:
            continue
        rows = basis(rows+by_weight[w])
        left = 1 << (n-len(rows))
        if left != prev:
            out[w] = prev-left
        prev = left
        if left == 1:
            break
    assert sum(out.values()) == (1 << n)-1
    return out


def probability(n, edges, words, rows):
    m = len(edges)
    # The first assignment has both signs of bias. The second has
    # constant odds 1/4 against the all-positive assignment.
    for weights, den in [([1+i % 6 for i in range(m)], 7), ([1]*m, 5)]:
        exact = sum(prod(a if x >> i & 1 else den-a
                         for i, a in enumerate(weights)) for x in words)
        even = sum(prod(den-2*a if x >> i & 1 else den
                        for i, a in enumerate(weights)) for x in span(rows))
        assert (exact << len(rows)) == even
        if den == 5:
            delta = min(sum(v in e for e in edges) for v in range(n))
            k = delta//2
            dist = min(x.bit_count() for x in words[1 << (n-1):])
            ratio = F(exact, 4**m)
            assert 1 <= ratio <= (1+F(1, 2**dist))*(1+F(1, 2**k))**(n-1)
    # The exact sum agrees with the return of the product state under
    # the parity projector, computed over its full diagonal at small m.
    if m <= 15:
        assert sum(4**(m-x.bit_count()) for x in range(1 << m)
                   if all(not parity(x & w) for w in rows)) == exact


def redundant_series(rows, checks, m, y, d):
    """Solve the eigenvector equations with all penalties on a smaller space.
    The state labels come from the independent rows. For every state compute
    the redundant penalty on one representative. This also works with 45
    terms on K6, where a full array indexed by 45 bits would be impractical.
    """
    def index(x):
        return sum(parity(x & r) << i for i, r in enumerate(rows))

    reps = {0: 0}
    for i in range(m):
        k = index(1 << i)
        if k not in reps:
            reps.update({v ^ k: u ^ (1 << i) for v, u in reps.items()})
    size = 1 << len(rows)
    assert len(reps) == size and len(basis(rows+checks)) == len(rows)
    cost = [sum(parity(reps[j] & w) for w in checks) for j in range(size)]
    assert not cost[0] and all(cost[1:])
    moves = [(index(1 << i), 1-2*(y >> i & 1)) for i in range(m)]
    psi = [[int(j == 0) for j in range(size)]]
    energy = [0]
    for k in range(1, d+1):
        u = [sum(sign*psi[-1][j ^ col] for col, sign in moves)
             for j in range(size)]
        energy.append(-u[0])
        if k == d:
            break
        psi.append([0]+[F(u[j]+sum(energy[i]*psi[k-i][j] for i in range(1, k)),
                           cost[j]) for j in range(1, size)])
    return energy


def short_example(name, n, edges, series, locality):
    m = len(edges)
    stars, words, dist = masks(n, edges)
    cs = defaultdict(list)
    for j, c in cycles(n, edges):
        cs[j].append(c)
    want = set(words)
    for j in range(5, n+1):
        fam = cs[j]
        assert len(basis([x ^ fam[0] for x in fam])) == m-n
        if m <= 15:
            got = {x for x in range(1 << m)
                   if all(not parity(x & (v ^ fam[0])) for v in fam[1:])}
            assert got == want
    # All supports of weight at most six. This independent list also
    # includes the unions of two disjoint triangles.
    squares = sorted(cs[4])
    six = sorted(set(cs[6]) | {x ^ y for x, y in combinations(cs[3], 2)
                               if (x ^ y).bit_count() == 6})
    rows = original_basis(squares+six)
    assert len(rows) == m-n and max(x.bit_count() for x in rows) == locality
    assert all(all(not parity(x & r) for r in rows) for x in words)
    if m <= 15:
        assert {x for x in range(1 << m)
                if x.bit_count() <= 5 and all(not parity(x & z) for z in words)
                } == {0, *squares}
    if locality == 6:
        a = (n+1)//3
        x = sum(1 << i for i, (u, v) in enumerate(edges) if a <= u < v < 2*a)
        assert x not in want and all(not parity(x & r) for r in squares)
        assert any(parity(x & r) for r in rows)
    counts = orders(n, words)
    assert min(counts) == min(dist, min(z.bit_count() for z in stars))
    print(name, 'n m', n, m, 'independent checks', len(rows),
          'square rank', len(basis(squares)), 'max size', locality,
          'distance to bipartite', dist, 'sectors by order', counts)
    probability(n, edges, words, rows)
    if not series:
        return
    reps = original_basis(rows + [1 << i for i in range(m)])[len(rows):]
    assert len(reps) == n
    base = block_energy(rows, m, 0, max(counts), False)
    hist = Counter()
    for y in span(reps)[1:]:
        d = min(c.bit_count() for c in words if parity(y & c))
        hist[d] += 1
        branch = block_energy(rows, m, y, d, False)
        assert base[:d] == branch[:d]
        coeff = coefficient_for_check_penalty(rows, m, y, words, d)
        assert branch[d]-base[d] == coeff > 0
    assert hist == counts
    if name == 'K6':
        y = 1
        alt = original_basis(squares[::2]+squares[1::2])
        assert len(alt) == m-n
        vals = []
        for checks in (rows, alt, squares):
            vals.append(coefficient_for_check_penalty(checks, m, y, words, n-1))
        assert vals[2] == F(4*(n-1), (n-3)**(n-2)*factorial(n-2))
        assert vals == [F(13421, 5400), F(341, 120), F(5, 486)]
        for checks, want_coeff in zip((rows, alt, squares), vals):
            e0, e1 = (redundant_series(rows, checks, m, target, n-1)
                      for target in (0, y))
            assert e0[:-1] == e1[:-1] and e1[-1]-e0[-1] == want_coeff
        print('K6 rows in lexicographic edge order', rows, alt)
        print('K6 one edge, leading coefficients for two bases and all squares',
              *(str(v) for v in vals))


if __name__ == "__main__":
    assert __debug__
    for n in [5, 6, 7]:
        short_example('K'+str(n), n, clique(n), n <= 6, 4)
    short_example('split', 7, split(7), True, 6)
    short_example('double_star', 7, double_star(1), True, 4)
    for t in range(1, 5):
        n = 4*t+3
        stars, words, dist = masks(n, double_star(t))
        hist = orders(n, words)
        assert dist == min(hist) == 2*t+1
        assert max(hist) == 3*t+1
        assert hist[2*t+1] == 1 << (n-1)
        if t >= 2:
            assert hist[2*t+2] == (1 << (n-1))-2 and hist[3*t+1] == 1
        print('double star', n, hist)
    for n in range(5, 15):
        stars, words, dist = masks(n, clique(n))
        h = orders(n, words)
        assert dist == (n-1)**2//4 and min(h) == n-1 and max(h) == dist
    print('Complete graphs through 14, local orders, sector ranks and biased probabilities OK')
