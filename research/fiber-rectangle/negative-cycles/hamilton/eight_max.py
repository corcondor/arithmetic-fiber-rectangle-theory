"""All-size K_4,n checks for eight_max.tex, including the 23 cones.

Python 3.10+ with assertions. No external packages. The direct small-case
cross-check uses the companion exchange_pairs.py in this directory.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement as cwr, permutations, product
from math import comb, isqrt, perm, prod

from exchange_pairs import direct, invariants, matrix, variables


class Poly(dict):
    """8 gap variables and v. Base-8 digits store individual exponents."""

    def __add__(self, other):
        if isinstance(other, int):
            other = {0: other}
        out = Poly(self)
        for m, a in other.items():
            out[m] = out.get(m, 0) + a
        return out

    __radd__ = __add__

    def __neg__(self):
        return self*(-1)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        if isinstance(other, int):
            return Poly((m, other*a) for m, a in self.items())
        out = Poly()
        for i, x in self.items():
            for j, y in other.items():
                out[i+j] = out.get(i+j, 0) + x*y
        return out

    __rmul__ = __mul__

    def __pow__(self, k):
        assert 1 <= k <= 4
        return self if k == 1 else self*(self**(k-1))


# Preorder. ij replaces the first ray i by (i+j)/2 in the first child
# and replaces j by (i+j)/2 in the second child. Leaves are m, l and u.
TREE = "04142447mmm1545mm011414041404llmmmm04011414lmmlm051545uu01mm06m03mm"


def certificate():
    stream = iter(TREE)
    counts = Counter()
    # All quartic gap monomials, for each v-degree from 0 through 4.
    keys = {sum(8**i for i in t)+j*8**8 for t in cwr(range(8), 4) for j in range(5)}
    assert len(keys) == 1650
    n = 62 + Poly({8**8: 1})

    def positive(p):
        assert all(p.get(m, 0) > 0 for m in keys)
        assert all(m in keys or a == 0 for m, a in p.items())
        counts['coefficients'] += len(keys)

    def check(rays):
        tag = next(stream)
        if tag.isdigit():
            i, j = int(tag), int(next(stream))
            assert i != j
            counts['cuts'] += 1
            # Multiply all new rays by 2. Homogeneity preserves signs.
            midpoint = [u+v for u, v in zip(rays[i], rays[j])]
            for h in (i, j):
                check([midpoint if k == h else [2*x for x in r]
                       for k, r in enumerate(rays)])
            return
        counts[tag] += 1
        a, b, c, d, e, f, r, s = [Poly({8**i: w for i, w in enumerate(row) if w})
                                   for row in zip(*rays)]
        x, y = a+2*b+3*c+4*d, e+2*f+3*r+4*s
        L = x+y
        X, Y = n*x, n*y
        h = X-Y
        P, T, R, U, V, W = [n*z for z in (a+2*b+c, a+c, a-c, e-r, e+r, e+2*f+r)]

        def signed(p, q, r, u, v, w):
            A = p*p+q*q+r*r+u*u+v*v+w*w
            B = p*q*r+u*v*w
            i, j, k = p*p-u*u-h*L, q*q-v*v-h*L, r*r-w*w-h*L
            return i*(j+k)+j*k-12*B*L+10*A*L**2-18*n*L**4

        F = signed(P, T, R, U, V, W)
        M = 10000*F+(639*n**4+4920*n**3-100000*n**2)*L**4
        if tag == 'm':
            positive(M)
        elif tag == 'u':
            positive(20*M-10000*n**3*h*L**3)
        else:
            assert tag == 'l'
            D = n*(F-signed(P+2*L, T-2*L, R, U, V, W))
            E = n*(F-signed(P, T, R, U+2*L, V+2*L, W))
            I = n**2*L**2*(2*X*X-4*Y*Y-(4*h+12*X)*L+20*L*L)
            J = n**3*(4*Y-n*L)*L**3
            for q, w in zip((D, E, I, J), (1, 100, 370, 20)):
                positive(10000*q+w*M)

    check([[int(i == j) for j in range(8)] for i in range(8)])
    assert next(stream, None) is None
    assert counts == {'cuts': 22, 'm': 17, 'u': 2, 'l': 4, 'coefficients': 57750}
    print('n >= 62: direct polynomial multiplication, 22 cuts, 23 leaves,',
          counts['coefficients'], 'strictly positive coefficients')


def two(n, y, a=None):
    """Y plain columns, a and b columns with one minus in distinct rows."""
    x = n-y
    if a is None:
        a = (x+1)//2
    b = x-a
    p = a*b
    assert min(y, a, b) >= 0
    nc = (3*x*y+4*p, 6*(n-2)*x*y+8*p*(x-2),
          6*(n-2)*(n-3)*x*y+8*p*(n*n-4*n+5-(2*n-5)*y-p))
    return nc, 2*p*((n-2)*y-n+1+p)


def rule(n):
    assert n >= 37
    k = (isqrt(13*n*n)-3*n)//2
    e = (n-k) % 2
    q = k*k+(3*n-12)*k-n*n+(5*n-2 if e else 6*n-12)
    H = ((k-1)*(q-3)+n-2 if e else (k-2)*(q+4)-n+2)
    return k, e, q, H, k+(q < 0)


def optima(n):
    """Predicted sorted multiplicity profiles, X >= Y, and b8."""
    out = {}
    if n <= 36:
        x, y = (n+1)//2, n//2
        out[(x, 0, 0, 0, y, 0, 0, 0)] = two(n, y, x)[0][2]
    if n == 4:
        out[(3, 1, 0, 0, 0, 0, 0, 0)] = out[(1, 1, 1, 1, 0, 0, 0, 0)] = 48
    if n == 35 or n >= 37:
        y = 11 if n == 35 else rule(n)[4]
        x = n-y
        out[((x+1)//2, x//2, 0, 0, y, 0, 0, 0)] = two(n, y)[0][2]
    assert len(set(out.values())) == 1
    return out


def partitions(n):
    for d in range(n//4+1):
        for c in range(d, (n-d)//3+1):
            for b in range(c, (n-c-d)//2+1):
                w = n-b-c-d, b, c, d
                p, q, r = variables(w)
                assert p*p >= q*q >= r*r
                yield w, p*p, q*q, r*r, 10*(p*p+q*q+r*r)-12*p*q*r


def finite():
    tables = [list(partitions(n)) for n in range(62)]
    count = 0
    for n in range(4, 62):
        best, winners = 1 << 50, set()
        for y in range(n//2+1):
            h = n-2*y
            count += len(tables[n-y])*len(tables[y])
            for xrow, p, q, r, G in tables[n-y]:
                p, q, r = p-h, q-h, r-h
                for yrow, u, v, w, H in tables[y]:
                    i, j, k = p-w, q-v, r-u
                    F = i*(j+k)+j*k+G+H-18*n
                    if F < best:
                        best, winners = F, set()
                    if F == best:
                        winners.add(xrow+yrow)
        assert optima(n) == {w: (3*perm(n, 4)-best)//2 for w in winners}
        if n in (4, 5, 34, 35, 36, 37, 38, 61):
            print(n, 'max', (3*perm(n, 4)-best)//2, sorted(winners))
    assert count == 14539720
    print('4 <= n <= 61:', count, 'pairs of partitions checked')


def rounding():
    exceptions = []
    for n in range(37, 1_000_001):
        k, e, q, H, y = rule(n)
        assert H and (H > 0) == (q >= 0)
        if (q >= 0) != (13*q+(-35 if e else 48) > 0):
            exceptions.append(n)
        if n < 10000 or n in exceptions:
            assert 2*H == two(n, k)[0][2]-two(n, k+1)[0][2]
            assert all(two(n, y)[0][2] > two(n, z)[0][2]
                       for z in range(k-3, k+5) if y != z)
    assert exceptions == [173, 3271, 6109, 63005, 117723]
    print('Exceptions to the limiting rule up to one million:', exceptions)


def step(u, v):
    return 18*u+65*v, 5*u+18*v


def advance(u, v, j):
    for _ in range(j):
        u, v = step(u, v)
    return u, v


def decode(u, v, e):
    n, rest = divmod(u+(46 if e else 48), 13)
    k, odd = divmod(v-3*n+12, 2)
    if not (rest or odd or (n-k) % 2 != e):
        return n, k


def seeds(e, q):
    """Representatives in sqrt(|D|) <= alpha < (18+5 sqrt(13))sqrt(|D|).
    For nonnegative coordinates an inverse step stays nonnegative exactly
    when both displayed inequalities hold. Reduction alternates the norm.
    """
    D = (140 if e else -192)-52*q
    assert D
    out = []
    # v <= 19*sqrt(|D|/13), with slack in the integer bound.
    for v in range(6*(isqrt(abs(D))+1)):
        for d in (D, -D):
            w = 13*v*v+d
            if w < 0:
                continue
            u = isqrt(w)
            if u*u != w or (65*v >= 18*u and 5*u >= 18*v):
                continue
            for j in range(4):
                a, b = advance(u, v, j)
                t = decode(a, b, e)
                if a*a-13*b*b != D or t is None:
                    continue
                while t[0] < 37:
                    a, b = advance(a, b, 4)
                    t = decode(a, b, e)
                out.append((u, v, j, *t))
                for _ in range(5):
                    n, k = decode(a, b, e)
                    assert rule(n)[:3] == (k, e, q)
                    a, b = advance(a, b, 4)
    return sorted(out)


def norm_checks():
    assert not any(seeds(e, q) for e, q in ((0, -2), (0, -1), (1, 0), (1, 1)))
    for e, q, starts in [(0, -3, [6109, 117723, 2269805]), (1, 2, [173, 3271, 63005]),
                         (0, 0, None)]:
        sol = seeds(e, q)
        if starts:
            assert sorted(t[3] for t in sol) == starts
        else:
            assert len(sol) == 6 and min(t[3] for t in sol) == 88
        print('e, q =', e, q, 'seeds (u, v, power, first n, k)', sol)


def cycles():
    for p in permutations((1, 2, 3)):
        q = (0,)+p
        yield tuple(q[(q.index(i)+1) % 4] for i in range(4))


CYC = tuple(cycles())
EIG = (-3, -1, 0, 1, 3)  # three times the eigenvalues of C


def operator_check():
    # Annihilate one delta function by the polynomial in 6C.
    # Relabelling the four columns takes it to every other basis vector.
    perms = list(permutations(range(4)))
    a = {p: int(p == perms[0]) for p in perms}
    for lam in EIG:
        a = {p: sum(a[tuple(p[j] for j in c)] for c in CYC)-2*lam*a[p]
             for p in perms}
    assert set(a.values()) == {0}
    z = Counter(tuple(p[j] for j in q) for p in CYC for q in CYC)
    assert len(z) == 12
    for p, mult in z.items():
        fixed = sum(i == j for i, j in enumerate(p))
        assert mult == {4: 6, 1: 3, 0: 2}[fixed]


def weights(rows, counts):
    """Direct moments on ordered column words, including multiplicity."""
    n = sum(counts)
    basis = [v for v in product(range(len(counts)), repeat=4)
             if all(v.count(i) <= a for i, a in enumerate(counts))]
    sizes = {v: prod(perm(a, v.count(i)) for i, a in enumerate(counts)) for v in basis}
    total = perm(n, 4)
    assert sum(sizes.values()) == total
    f = {v: prod(rows[i][j] for i, j in enumerate(v)) for v in basis}
    a = dict(f)
    moments = []
    for i in range(5):
        moments.append(Q(sum(sizes[v]*f[v]*a[v] for v in basis), total*6**i))
        a = {v: sum(a[tuple(v[j] for j in c)] for c in CYC) for v in basis}
    # Lagrange polynomials at the eigenvalues of 3C.
    out = {}
    for lam in EIG:
        p = [Q(1)]
        for mu in EIG:
            if mu != lam:
                p = [(3*x-mu*y)/(lam-mu) for x, y in zip([0]+p, p+[0])]
        out[Q(lam, 3)] = sum(a*b for a, b in zip(p, moments))
    assert sum(out.values()) == 1 and min(out.values()) >= 0
    for j in range(5):
        assert moments[j] == sum(x**j*p for x, p in out.items())
    return out, moments[1], moments[2]


def energies(n, y, a):
    rows = [(1, -1, 1), (1, 1, -1), (1, 1, 1), (1, 1, 1)]
    w, first, second = weights(rows, (y, a, n-y-a))
    (b4, b6, b8), d = two(n, y, a)
    assert first == 1-Q(2*b8, 3*perm(n, 4))
    assert second == 1-Q(b6, 3*perm(n, 3))-Q(2*b4, 9*perm(n, 2))+Q(8*d, 9*perm(n, 4))
    return w, first, first*first-second


def bracket(w, g, shift=90):
    # Monotone secular equation. All endpoints and signs are rational.
    assert 0 < g < Q(1, 2)
    lo, hi = -g, g
    for _ in range(shift):
        t = (lo+hi)/2
        if sum(p/(1+g*x-t) for x, p in w.items()) < 1:
            lo = t
        else:
            hi = t
    return lo, hi


def quantum():
    operator_check()
    assert energies(4, 2, 2)[1:] == (-Q(1, 3), 0)
    _, a, b = weights([(1, 1, 1, 1), (1, -1, 1, -1),
                       (1, 1, -1, -1), (1, -1, -1, 1)], (1, 1, 1, 1))
    assert (a, a*a-b) == (-Q(1, 3), -Q(4, 9))
    for y, i, expected in ((17, 18, -Q(384, 1225)), (11, 12, -Q(11324, 62475))):
        _, a, b = energies(35, y, i)
        assert (a, b) == (-Q(1, 35), expected)
        print('n = 35, plain columns =', y, 'first two energy coefficients', a, b)
    for n in [88, 173, 6109, 10036]:
        k, e, q, H, _ = rule(n)
        p = energies(n, k, (n-k+1)//2)[0]
        r = energies(n, k+1, (n-k)//2)[0]
        for j in [1, 2, 3, 10]:
            g = Q(j, n*n)
            L, U = bracket(p, g)
            V, W = bracket(r, g)
            assert W < L or U < V
            if n == 88:
                assert (W < L) == (j >= 2)
                print('n = 88, n^2 g =', j, 'lower of the two energies at Y =', k+(W < L))
            if n == 10036:
                assert (W < L) == (j >= 3)
    print('Secular equation: strict rational comparisons for 4 sizes and 4 couplings')


def small():
    total = 0
    for n in (4, 5):
        best = 0
        for w in cwr(range(8), n):
            counts = tuple(w.count(i) for i in range(8))
            nc, d = direct(matrix(counts))
            assert (nc, d) == invariants(counts)[:2]
            best = max(best, nc[2])
            total += 1
        assert best == max(optima(n).values())
    assert total == comb(11, 7)+comb(12, 7)
    for n in range(4, 18):
        for y in range(n+1):
            for a in range(n-y+1):
                row = (y, 0, 0, 0, a, n-y-a, 0, 0)
                assert invariants(row)[:2] == two(n, y, a)
    print('Direct cycle and disjoint-pair counts for', total, 'tables at n=4,5')
    print('All two-star counts checked against the atlas coordinates through n=17')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Run without -O or PYTHONOPTIMIZE")
    certificate()
    finite()
    rounding()
    norm_checks()
    small()
    quantum()
