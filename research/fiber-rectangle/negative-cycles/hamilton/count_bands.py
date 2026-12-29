"""A single length and the first overlap of adjacent levels. Python 3.10+.

All calculations below use integers or fractions. The only graph objects
are lists of edges, masks of actual circles and ordered label lists.
"""
from collections import defaultdict, deque
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, gcd, isqrt, perm


def host(r, s=0):
    """s=0 denotes the clique."""
    if s:
        return list(product(range(r), range(s)))
    return list(combinations(range(r), 2))


def slots(r, s):
    edges = host(r, s)
    bits = {e: 1 << i for i, e in enumerate(edges)}
    if not s:
        bits.update({(j, i): v for (i, j), v in list(bits.items())})
    return bits


def circle_list(r, s, k, bits):
    """No repeated starts or orientations. Labels of the two parts are separate."""
    for part in combinations(range(r), k):
        for rest in permutations(part[1:]):
            x = part[:1]+rest
            if not s:
                if x[1] < x[-1]:
                    yield sum(bits[x[i-1], x[i]] for i in range(k))
                continue
            for y in permutations(range(s), k):
                if y[0] < y[-1]:
                    yield sum(bits[x[i], y[i]] | bits[x[i+1-k], y[i]] for i in range(k))


def unit(r, s, k):
    return perm(r-1, k-1)*perm(s-1, k-1) if s else perm(r-2, k-2)


def matching(r, s, k, m):
    """Formula (34), including cases with a short measured length."""
    n = min(m, k if s else k//2)
    result = 0
    for j in range(1, n+1):
        if s:
            inc = Q(perm(2*k-j-1, j-1), unit(r, s, j))
        else:
            inc = Q(2**(j-1)*perm(k-j-1, j-1), perm(r-2, 2*j-2))
        result += (-2)**(j-1)*comb(m, j)*inc
    return result


def quotient(r, s, edges):
    """Each original edge toggles all fundamental circles containing it."""
    index = {e: i for i, e in enumerate(edges)}
    flip = [0]*len(edges)
    d = 0
    for i, j in edges:
        if not i or (s and not j):
            continue
        basis = [(i, j), (0, j), (i, 0), (0, 0)] if s else [(i, j), (0, i), (0, j)]
        for e in basis:
            flip[index[e]] |= 1 << d
        d += 1
    # Start simultaneously at the all-positive and all-negative signatures.
    dist = [-1]*(1 << d)
    queue = deque([0] if s else [0, (1 << d)-1])
    for a in queue:
        dist[a] = 0
    while queue:
        a = queue.popleft()
        for f in flip:
            b = a ^ f
            if dist[b] < 0:
                dist[b] = dist[a]+1
                queue.append(b)
    assert min(dist) == 0
    return dist


def histogram(r, s, edges, circles, states):
    """A chord occurs in just one of the fundamental circles."""
    chords = [p for p, (i, j) in enumerate(edges) if i and (not s or j)]
    table = [0]*states
    for h in circles:
        c = sum(((h >> pos) & 1) << j for j, pos in enumerate(chords))
        table[c] += 1
    step = 1
    while step < len(table):
        for p in range(0, len(table), 2*step):
            for i in range(p, p+step):
                a, b = table[i], table[i+step]
                table[i], table[i+step] = a+b, a-b
        step *= 2
    return [(len(circles)-a)//2 for a in table]


def all_counts(r, s=0):
    edges, bits = host(r, s), slots(r, s)
    dist = quotient(r, s, edges)
    counts, totals = {}, {}
    for k in range(2 if s else 3, r+1):
        circles = list(circle_list(r, s, k, bits))
        n = len(circles)
        assert len(set(circles)) == n
        assert 2*k*n == perm(r, k)*(perm(s, k) if s else 1)
        P = unit(r, s, k)
        first = [h for h in circles if h & 1]
        assert len(first) == P
        for e in edges[1:]:
            pair = sum(bool(h & bits[e]) for h in first)
            if s:
                w = (Q(1, s-1) if not e[0] else Q(1, r-1) if not e[1] else
                     Q(2*k-3, (r-1)*(s-1)))
            else:
                w = Q(1, r-2) if e[0] <= 1 else Q(2*(k-3), (r-2)*(r-3))
            assert Q(pair, P) == w
        for m in range((r if s else r//2)+1):
            neg = sum(bits[i, i] if s else bits[2*i, 2*i+1] for i in range(m))
            raw = sum((neg & h).bit_count() % 2 for h in circles)
            assert raw == P*matching(r, s, k, m)
        counts[k] = histogram(r, s, edges, circles, len(dist))
        totals[k] = n

    sq = 2 if s else 4
    qn = totals[sq]
    for state, m in enumerate(dist):
        q = counts[sq][state]
        assert qn*m <= q*(r-1)*(s-1 if s else r-2)
        if not s:
            t, tn = counts[3][state], totals[3]
            assert tn*m <= min(t, tn-t)*comb(r-1, 2)
        for k in counts:
            b, N = counts[k][state], totals[k]
            v = min(b, N-b)
            assert v <= unit(r, s, k)*m
            if k >= (3 if s else 4):
                assert 2*v*qn >= q*N
            if m*2 < r and r >= 6:
                # For the clique undo the possible sign reversal first.
                if s or k % 2 == 0:
                    assert b <= unit(r, s, k)*m
                if 2*m*unit(r, s, k) <= N:
                    assert (r-2)*v >= unit(r, s, k)*m*(r-2-2*(m-1))
    print("Host", (r, s) if s else r, "classes modulo switching", len(dist),
          "lengths", len(counts), "largest minimum", max(dist))
    return len(dist)*len(counts)


def square_support(r, s, cap):
    """All supports of at most cap edges fit in the top left cap by cap box."""
    masks = {(i, j): 0 for i in range(cap) for j in range(cap)}
    for p, (ij, uv) in enumerate(product(combinations(range(r), 2),
                                           combinations(range(s), 2))):
        for e in product(ij, uv):
            if e in masks:
                masks[e] |= 1 << p
    book = []
    P = (r-1)*(s-1)
    for m in range(cap+1):
        values = set()
        for neg in combinations(masks.values(), m):
            h = 0
            for a in neg:
                h ^= a
            values.add(h.bit_count())
        assert min(values) == m*P-m*(m-1)*(s-1)
        assert max(values) == m*P-m*(m-1)
        assert all((b-m*P) % 2 == 0 for b in values)
        ordered = sorted(values)
        assert all((y-x)*(r-2) <= 4*(m-1)*P for x, y in zip(ordered, ordered[1:]))
        book.append(values)
    J = next(m for m in range(cap) if max(book[m]) >= min(book[m+1]))
    assert J*(J-1) < r <= J*(J+1)
    if r % 2 == s % 2 == 0:
        assert all(not a & b for a, b in zip(book, book[1:]))
    print("Squares", (r, s), "J", J, "support sizes", [len(seq) for seq in book],
          "common counts at J", sorted(book[J] & book[J+1]))
    return book


def arithmetic():
    # Check the signed gap for many side pairs and for all admissible levels
    # near the claimed first change, using integer endpoint counts.
    tests = 0
    for r in range(10, 4000):
        m = (isqrt(1+4*r)-1)//2
        m += int(m*(m+1) < r)
        for s in (r, r+1, 2*r+1, r*r, 10**20+r):
            P = (r-1)*(s-1)
            for h in range(max(0, m-2), min(m+3, (r-1)//2)):
                gap = ((h+1)*P-h*(h+1)*(s-1))-(h*P-h*(h-1))
                assert (gap > 0) == (h < m) and gap != 0
                tests += 1
    print("Signed square gaps", tests)
    stars = 0
    for p, q in product(range(1, 26), repeat=2):
        if 3*p < q or gcd(p, q) != 1:
            continue
        for i in (5, 29, 10000):
            h = (pow(p, -1, q) if q > 1 else 0)+q*i
            l, d = q*h, p*h
            m = 1+(l-1)*d
            assert m*(m-1) % l == (m-1)*(m-2) % (l-1) == 0
            r = 1+m*(m-1)//l
            s = 1+(m-1)*(m-2)//(l-1)
            assert 2*m < r < s and l*(s-r) == d*(m-2*l)
            assert Q(m*(r-m), r-1) == Q((m-1)*(s-m+1), s-1) == m-l
            stars += 1
    print("Pairs of stars from rational parameters", stars)


def partitions(n, cap):
    if n == 0:
        yield ()
    for j in range(1, min(n, cap)+1):
        for tail in partitions(n-j, j):
            yield (j,)+tail


def extremizers():
    checks = 0
    for n in range(1, 25):
        moments = [(sum(a*a for a in p), sum(a**3 for a in p))
                   for p in partitions(n, n)]
        for p in range(-6, 38):
            # Three times f_(p/3) on a unit grid, including the dust option.
            def f(x):
                return p*x*x-2*x**3

            values = [p*a-2*b for a, b in moments]
            assert min(0, min(values)) == min(0, f(n))
            equal = []
            for j in range(1, n+1):
                x, y = divmod(n, j)
                equal.append((j-y)*f(x)+y*f(x+1))
            assert max(values) == max(equal)
            # The continuous maximizer among equal j-part lists.
            if p > 0:
                j = 1
                while 2*n*(2*j+1) > p*j*(j+1):
                    j += 1
                candidates = [Q(p*n**2, i)-Q(2*n**3, i*i)
                              for i in range(1, 6*n+2)]
                assert candidates[j-1] == max(candidates) > 0
                assert max(values) <= candidates[j-1]
            checks += 1
    print("Discrete degree optimizations and continuous crossings", checks)


def polynomial():
    # After T = A*x where A^3 = 3/2, both r and z are rational polynomials.
    # Work as Laurent polynomials in x. Coefficients of x^0,x^-1,x^-2
    # must all vanish, while the actual coefficient of x^-2 changes by
    # -2 when the constant in z is increased by one.
    def add(a, b):
        return {i: a.get(i, 0)+b.get(i, 0) for i in set(a) | set(b)}

    def times(a, b):
        out = defaultdict(int)
        for i, u in a.items():
            for j, v in b.items():
                out[i+j] += u*v
        return dict(out)

    def shift(a, scale, power):
        return {i-3*power: y*scale*Q(2, 3)**power for i, y in a.items()}

    for xi in range(-100, 101):
        for delta in [-1, 0, 1]:
            z = {2: Q(3, 2), 1: -Q(3, 4), 0: Q(21, 40)+Q(xi, 2)+delta}
            value = add({0: 1}, shift(z, -2, 1))
            value = add(value, shift(times(z, z), xi, 2))
            choose = {0: 1}
            for j in range(1, 6):
                choose = times(choose, add(z, {0: 1-j}))
                choose = {i: x*Q(1, j) for i, x in choose.items()}
                if j >= 3:
                    value = add(value, shift(choose, -(-2)**(j-1), j-1))
            assert value[0] == value[-1] == 0
            assert value[-2] == -2*delta

        for case in (1, 2):
            h = case+2*xi
            c = Q((261 if case == 1 else 341)+160*xi, 240)
            z = {2: Q(3, 2), 1: -Q(3, 4), 0: Q(21, 40)+Q(xi, 2), -1: -c}
            value = add({0: 1}, shift(z, -2, 1))
            value = add(value, shift(times(z, z), xi, 2))
            choose = {0: 1}
            for j in range(1, 7):
                choose = times(choose, add(z, {0: 1-j}))
                choose = {i: x*Q(1, j) for i, x in choose.items()}
                if j >= 3:
                    value = add(value, shift(choose, -(-2)**(j-1), j-1))
                if j == 3:
                    value = add(value, shift(choose, -4*h, 3))
                    assert shift(choose, -4*h, 3)[-3] == -Q(2*h, 3)
                if j == 5:
                    assert value[-3]+Q(2*h, 3) == 2*c-Q(63, 40)
                if j == 6:
                    assert shift(choose, 32, 5)[-3] == Q(1, 15)
            assert value[0] == value[-1] == value[-2] == value[-3] == 0
    print("Fifth- and sixth-order expansions, 201 offsets, both families")


def certificates():
    for r, q in [(10009, 518), (100043, 2437), (1000113, 11383), (10000199, 52993)]:
        a, b = middle_test(r, q)
        assert a > 0 >= b
        assert round_guess(r) == q+1
        print("Middle length", (r+3)//2, "on K", r, "ceiling", q+1, "J", q)


def blocks(r, s=0):
    """Use all list labels for two blocks and both sign choices of each swap."""
    bits = slots(r, s)
    sq = list(circle_list(r, s, 2 if s else 4, bits))
    if s:
        assert (r, s) == (6, 6)
        xseq = [tuple(range(6)), (1, 0, 2, 3, 4, 5),
                (0, 1, 2, 4, 3, 5), (1, 0, 2, 4, 3, 5)]
        signs = [[(0, 0)], [(0, 0), (0, 1), (3, 2), (3, 4)],
                 [(0, 0), (1, 1), (2, 2), (3, 3), (4, 4), (5, 5)]]
    else:
        assert r == 8
        xseq = [tuple(range(8)), (0, 2, 1, 3, 4, 5, 6, 7),
                (0, 1, 2, 3, 4, 6, 5, 7), (0, 2, 1, 3, 4, 6, 5, 7)]
        signs = [[(0, 1)], [(0, 1), (0, 3), (4, 5), (5, 6)],
                 [(0, 1), (2, 3), (4, 5), (6, 7)]]
    neg = [sum(bits[e] for e in case) for case in signs]

    # Enumerate opposite signs directly for each of the four ordered lists.
    total = [0]*len(neg)
    freq = [[0, 0, 0] for _ in neg]
    joint = [0]*len(neg)
    pairs = [(x, y) for x in sq for y in sq if x < y and not x & y]
    vertices = {}
    for x in sq:
        vertices[x] = {a for (i, j), b in bits.items() if x & b
                       for a in [i, j+r if s else j]}
    pairs = [(x, y) for x, y in pairs if vertices[x].isdisjoint(vertices[y])]
    assert pairs
    ys = list(permutations(range(s))) if s else [()]
    for xx in permutations(range(r)):
        for yy in ys:
            if s:
                masks = [sum(bits[xx[i], yy[u[i]]] | bits[xx[(i+1) % r], yy[u[i]]]
                             for i in range(r)) for u in xseq]
            else:
                masks = [sum(bits[xx[u[i-1]], xx[u[i]]] for i in range(r))
                         for u in xseq]
            for which, h in enumerate(neg):
                a, b, c, d = [1-2*((m & h).bit_count() % 2) for m in masks]
                assert a*b*c*d == 1
                z = (a != b)+(a != c)
                freq[which][z] += 1
                total[which] += int(a < 0)
                # Four times the diagonal contribution of P1 P2.
                joint[which] += a*(a-b-c+d)
    for ix, h in enumerate(neg):
        n0, n1, n2 = freq[ix]
        N = n0+n1+n2
        assert N == perm(r, r)*perm(s, s)
        assert joint[ix] == 4*n2
        eta = Q(sum((x & h).bit_count() % 2 for x in sq), len(sq))
        eta2 = Q(sum(((x & h).bit_count() % 2)*((y & h).bit_count() % 2)
                     for x, y in pairs), len(pairs))
        assert eta2 == Q(n2, N)
        p = Q(min(total[ix], N-total[ix]), N)
        alpha = Q(n1+2*n2, N)
        beta = alpha*alpha-Q(n1+4*n2, N)
        assert alpha == 2*eta
        assert 2*p >= 1-Q(n0, N) >= alpha**2/(alpha**2-beta)
        if not s and ix == 0:
            assert (alpha, beta, p) == (Q(2, 7), -Q(10, 49), Q(2, 7))
        print("Blocks", (r, s) if s else r, ix, "lists", N, "Z", freq[ix],
              "alpha", alpha, "beta", beta, "minority", p)




def middle_test(r, J):
    """Rigorous exclusion up to J-1 and overlap at J. Odd r and 2k = r+3."""
    k = (r+3)//2
    assert r % 2 and 12 <= k and 4 <= J and 2*(J+1) < r
    assert 4*k*(J+1) < r*(r-1)

    def T(j, z):
        return Q(2**(z-1)*perm(k-j-1, z-1), perm(r-2, j+z-2))

    for j in range(3, 7):
        assert all(T(j, i+1) < T(j, i) for i in range(1, j))
    D = T(3, 1)-T(3, 3)
    assert 3*J*D+2*J*T(4, 4) < T(3, 3)
    m = J-1
    upper = (4*comb(m, 3)*T(3, 3)+4*m*m*D
             -8*(comb(m, 4)-comb(m, 2))*T(4, 4)+16*comb(m, 5)*T(5, 1))
    lower = sum((-2)**(j-1)*comb(J, j)*T(j, j) for j in range(3, 7))
    return 1-Q(2*m, r-2)-upper, 1-Q(2*J, r-2)-lower


def round_guess(r):
    """Enclose A r^(2/3) minus 3 r^(1/3)/(4A) plus 21/40 via an integer cube."""
    # y = A r^(2/3), so r^(1/3)/A = r/y.
    scale = 10**18
    lo, hi = 0, 2*r*scale
    while hi-lo > 1:
        t = (lo+hi)//2
        if 2*t**3 <= 3*r*r*scale**3:
            lo = t
        else:
            hi = t
    def z(t):
        return Q(t, scale)-Q(3*r*scale, 4*t)+Q(21, 40)

    def ceil(x):
        return -(-x.numerator//x.denominator)

    assert ceil(z(lo)) == ceil(z(hi))
    return ceil(z(lo))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so the assertions execute.")
    checks = sum(all_counts(n) for n in range(4, 8))
    checks += sum(all_counts(*p) for p in [(3, 5), (4, 5), (4, 6), (5, 5)])
    print("Signing and length combinations", checks)
    square_support(10, 11, 4)
    square_support(12, 67, 4)
    sq = square_support(16, 16, 5)
    assert [(min(x), max(x)) for x in sq[4:]] == [(720, 888), (825, 1105)]
    arithmetic()
    extremizers()
    polynomial()
    certificates()
    blocks(8)
    blocks(6, 6)
