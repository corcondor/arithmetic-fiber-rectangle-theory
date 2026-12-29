"""From Hamilton cycle signs to periodic Ising chains.
Run with python -B chain.py next to fixed.py. Python 3.10+, standard library.
The inequalities, root brackets and exact comparisons use only integers and
fractions. Floating point is restricted to a separate quadrature cross-check.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import comb, cos, fsum, isqrt, log1p, pi, prod, sqrt, tan

from fixed import graph, tours, basis, transform, mul, plus

if not __debug__:
    raise RuntimeError("Run without -O")

S = 10**32
CROSS = ((3, 7, 9), (4, 4, 11))
PAIR = ((3, 5), (4, 4))


def bounds(x):
    return F(x*S//1, S), -F((-x*S)//1, S)


def atan_inv(a):
    # Odd Taylor series. Use two successive truncations.
    x = F(1, a)
    y = sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(30))
    return y, y + x**61/61


a1, b1 = atan_inv(5)
a2, b2 = atan_inv(239)
PI0, PI1 = bounds(16*a1-4*b2)[0], bounds(16*b1-4*a2)[1]
assert F("3.14") < PI0 < PI1 < F(22, 7)


def cos_pair(x):
    assert 0 <= x <= 2
    y = term = F(1)
    for k in range(1, 20):
        term *= -x*x / ((2*k-1)*(2*k))
        y += term
    return bounds(y)[0], bounds(y-term*x*x/(39*40))[1]


@lru_cache(maxsize=None)
def mode_cos(n, j):
    # Cos of pi*j/n. Reduce to the first quadrant.
    j = min(j, 2*n-j)
    if 2*j > n:
        a, b = mode_cos(n, n-j)
        return -b, -a
    return cos_pair(PI1*j/n)[0], cos_pair(PI0*j/n)[1]


def root(x):
    assert x >= 0
    k = isqrt((x*S*S)//1)
    return F(k, S), F(k+1, S)


@lru_cache(maxsize=None)
def energy(n, g):
    # Rigorous bounds on n minus the antiperiodic sum.
    lo = hi = F(n)
    for j in range(1, 2*n, 2):
        a, b = mode_cos(n, j)
        lo -= root(1+g*g-2*g*a)[1]
        hi -= root(1+g*g-2*g*b)[0]
    return lo, hi


def interval(parts, g):
    return tuple(sum(energy(n, g)[i] for n in parts) for i in (0, 1))


def difference(pair, g):
    a, b = interval(pair[0], g)
    c, d = interval(pair[1], g)
    return a-d, b-c


def display(name, iv, digits=12):
    lo, hi = iv
    a, b = int((lo*10**digits)//1), -int((-hi*10**digits)//1)
    assert a <= b <= a+1
    print(name, "lower and upper in 1e-"+str(digits), a, b)


def power_bounds(n, g):
    # Work in the spin basis with an integer nonnegative matrix
    # q*(2n I - H), g=p/q. A positive trial vector supplies both bounds.
    p, q = g.numerator, g.denominator
    states = range(1 << n)
    inv = (1 << n)-1
    rot = [((s << 1) & inv) | (s >> (n-1)) for s in states]
    diag = [2*q*(n-(s ^ rot[s]).bit_count()) for s in states]
    nbr = [[s ^ (1 << k) for k in range(n)] for s in states]
    u = [1]*len(states)
    for step in range(1, 702):
        v = [diag[s]*u[s] + p*sum(u[y] for y in nbr[s]) for s in states]
        if step % 20 == 0:
            r = [F(x, y*q) for x, y in zip(v, u)]
            lo = 2*n-max(r)
            hi = 2*n-min(r)
            if hi-lo < F(1, 10**12):
                return lo, hi
        u = v
    raise AssertionError((n, g, "insufficient power iterations"))


def spins():
    count = 0
    for n in range(1, 10):
        for g in (F(1, 3), F(3, 4), F(1), F(5, 4), F(2)):
            a, b = power_bounds(n, g)
            c, d = energy(n, g)
            assert a <= d and c <= b
            assert d-c < F(1,10**26)
            count += 1
    print("spin matrices by rational component ratios", count, "largest dimension", 2**n)


def exact_series(n, order):
    # Perturb in the complement-even spin sector, identifying s and NOT s.
    # For each orbit use its per-state amplitude, with the 0 orbit normalized to 1.
    mask = (1 << n)-1
    states = range(1 << (n-1))
    def canon(s):
        return min(s, s ^ mask)
    nb = [[canon(s ^ (1 << j)) for j in range(n)] for s in states]
    cost = [2*(s ^ (((s << 1) & mask) | (s >> (n-1)))).bit_count() for s in states]
    assert not cost[0] and all(cost[1:])
    vec = [[F(int(s == 0)) for s in states]]
    e = [F(0)]
    for j in range(1, order+1):
        rhs = [sum(vec[-1][y] for y in nb[s]) for s in states]
        e.append(-rhs[0])
        next_vec = [F(0)]
        for s in range(1, len(cost)):
            next_vec.append((rhs[s]+sum(e[k]*vec[j-k][s] for k in range(1, j)))/cost[s])
        vec.append(next_vec)
    return e


def perturb():
    seq = {n: exact_series(n, 12) for n in range(1, 13)}
    for r in range(1, 11):
        row = [seq[r][j]-2*seq[r+1][j]+seq[r+2][j] for j in range(r+1)]
        assert not any(row[:-1])
        assert row[r] == -F(comb(2*r-2, r-1), 4**(r-1))
        print("rectangle", r, "coefficient in g", row[r], "in lambda", row[r]*4**r)


def signs(P, p, cubic):
    u = (1-2*p)**4
    a, b = (1+u)/2, (1-u)/2
    R = prod(a**j+b**j for j in P)
    if cubic:
        # Independent direct check on the eight internal edges.
        prob = F(0)
        for x in range(256):
            if len({(w & x).bit_count() % 2 for w in (185, 213, 122, 206)}) == 1:
                prob += p**x.bit_count()*(1-p)**(8-x.bit_count())
        assert prob == (1+5*(1-2*p)**4+2*(1-2*p)**6)/8
        R *= prob**(2*sum(P))
    return R


def check_graphs():
    count = 0
    for cubic, family in ((False, [(1,), (2,), (3,), (2, 3), *PAIR]),
                          (True, [(1,), (2,), (1, 1)])):
        for P in family:
            n, E = graph(P, cubic)
            h, W = basis(tours(n, E))
            C, _ = transform(len(E), W)
            assert h == 2**((5 if cubic else 1)*sum(P)-len(P))
            for p in (F(0), F(1,8), F(1,4), F(3,8), F(1,2)):
                ans = sum(k*p**i*(1-p)**(len(E)-i) for i,k in enumerate(C))
                assert ans == signs(P, p, cubic)
                count += 1
    print("graph, enumerated tours and rational biases", count)
    d = signs(PAIR[0], F(1,4), False)-signs(PAIR[1], F(1,4), False)
    assert d == F(66325500,32**8)
    print("48 vertices bias 1/4 difference", d)
    display("48 vertices g=1", difference(PAIR, F(1)))


def poly(P):
    u = [1]
    for n in P:
        u = mul(u, [1]+[0]*(n-1)+[1])
    return u


def mode_power(n, k):
    # 4^k times the sum of cos^(2k)(theta/2) over the antiperiodic modes.
    return n*(comb(2*k,k) + 2*sum((-1)**a*comb(2*k,k-n*a)
                                   for a in range(1,k//n+1)))


def crossings():
    a, b = CROSS
    f = plus(poly(a), poly(b), -1)
    q = [1, 0, -1, -2, -2, -3, -3, -2, -2, -1, 0, 1]
    assert f == [0]*3 + mul(q, [1, -2, 1]) + [0]*3
    assert sum(q) < 0 and q == q[::-1]
    for j, expected in ((12908749, 1), (12908750, -1)):
        p = F(j, 10**8)
        assert expected*(signs(a, p, False)-signs(b, p, False)) > 0
    print("unique probability crossing p in (0.12908749, 0.12908750)")
    counts = Counter()
    for k in range(300):
        v = sum(mode_power(n,k) for n in a) - sum(mode_power(n,k) for n in b)
        s = int(v > 0)-int(v < 0)
        expected = 0 if k < 3 else -1 if k < 8 or k >= 37 else 1
        assert s == expected
        counts[s] += 1
    assert 1+mode_cos(9, 1)[1] < F(194,100)
    assert 1+mode_cos(11, 1)[0] > F(1958,1000)
    assert 19*970**300 < 2*979**300
    print("signed cosine moments through k=299 (zero,negative,positive)",
          counts[0],counts[-1],counts[1])
    for j, expected in ((73479578, -1), (73479579, 1)):
        a0, a1 = difference(CROSS, F(j,10**8))
        assert min(expected*a0, expected*a1) > 0
    print("unique energy crossing below one g in (0.73479578, 0.73479579)")
    display("114 vertices g=1", difference(CROSS, F(1)))
    assert difference(CROSS, F(1))[0] > 0


def partitions(n, low=1):
    if not n:
        yield ()
    for j in range(low,n+1):
        for u in partitions(n-j, j):
            yield (j,)+u


def distinct():
    total = 0
    for t in range(1, 31):
        family = list(partitions(t))
        # Each row is an exact rational comparison at fixed T.
        for u,v in ((1,2), (2,3), (15,17), (41,127)):
            weights = [0]+[v**j+u**j for j in range(1,t+1)]
            assert len({prod(weights[j] for j in P) for P in family}) == len(family)
        ivs = sorted(interval(P, F(1)) for P in family)
        assert all(a[1] < b[0] for a,b in zip(ivs, ivs[1:]))
        total += len(family)
    print("partitions through total 30", total, "four rational ratios and g=1")


def integrals():
    # Numerical smoke test only. The proof uses the determinant identity.
    checked = 0
    for A, B in (PAIR, CROSS, ((1,5,7), (3,4,6)), ((1,1,1,1), (4,))):
        for g in (.25, .5, .9, 1., 1.25, 2., 4.):
            def value(P):
                return sum(n-fsum(sqrt(1+g*g-2*g*cos(pi*j/n))
                                  for j in range(1,2*n,2)) for n in P)
            def sample(u):
                k = (1+g*g+u*u)/(2*g)
                t = 1/(k+sqrt((k-1)*(k+1)))
                logratio = fsum(log1p(t**n) for n in A)-fsum(log1p(t**n) for n in B)
                return logratio*(1+u*u)
            steps = 8192
            h = fsum(sample(tan(pi*(k+.5)/(2*steps))) for k in range(steps))
            assert abs(value(A)-value(B)+h/steps) < 2e-8
            checked += 1
    print("numerical integral comparisons with tolerance 2e-8", checked)


if __name__ == "__main__":
    check_graphs()
    spins()
    perturb()
    crossings()
    distinct()
    integrals()
