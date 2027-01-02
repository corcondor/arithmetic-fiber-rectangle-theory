"""Exact certificates for spectrum.pdf, Python 3.10+, standard library.

Original questions by Yuta Shibahara (corcondor).
Joint work by Yuta Shibahara and AI.  Unrefereed.
All polynomial coefficient arrays are in ascending order.
"""

from fractions import Fraction as F
from math import comb, factorial, gcd, isqrt, lcm

if not __debug__:
    raise RuntimeError("Run without -O. The assertions are the certificates.")


def dec(x, digits=7):
    """Truncate a rational towards zero for reporting only."""
    n = abs(x) * 10**digits // 1
    return ("-" if x < 0 else "") + f"{n // 10**digits}.{n % 10**digits:0{digits}}"


# Adapted from Part XVI, norms.py. No matrix products enter direct().
def jet(N):
    W = [0, 1]
    V = [0]
    for i in range(1, N + 1):
        if i > 1:
            W.append(sum((1 - 2 * j) * W[i - j] * V[j] for j in range(1, i)))
        V.append(sum(j * W[j] * W[i - j + 1] for j in range(1, i + 1)))
    B = W
    for _ in range(3):
        B = [
            sum(W[i] * (j - i + 1) * B[j - i + 1] for i in range(1, j + 1))
            for j in range(N + 1)
        ]
    sq = [sum(W[i] * W[j - i] for i in range(1, j)) for j in range(N + 2)]
    K = [0] + [sum(W[i] * sq[j + 2 - i] for i in range(1, j + 1)) for j in range(1, N + 1)]
    return W, B, K


def direct(N):
    W, B, K = jet(N)
    # H_{n+1}=(P_t-n)H_n. Each row holds ascending t powers.
    h = [[]] + [[0] * (j - 1) + [B[j]] for j in range(1, N + 1)]
    L = [[], [1]]
    for n in range(1, N):
        for j in range(N, n, -1):
            y = [(j - n) * v for v in h[j]]
            for i in range(n, j):
                c = 2 * (j + 1) * i * i * K[j - i]
                for k, v in enumerate(h[i]):
                    y[k + j - i - 1] += c * v
            h[j] = y
        m = n + 1
        L.append([4**n * v for v in h[m]])
        assert L[m][0] == 8**n * factorial(n) ** 2 * factorial(m + 1) // 2
        assert L[m][-1] == 4**n * factorial(n) * B[m]
        assert all((-1) ** i * c > 0 for i, c in enumerate(L[m]))
    assert L[3] == [16 * 192, -16 * 984, 16 * 900]
    return L, W, B, K


def data(n):
    w, b, k = jet(n + 1)
    assert all(2 * b[i + 1] % (i + 2) == 0 for i in range(n + 1))
    top = [2 * abs(b[j + 1]) // (j + 2) for j in range(n + 1)]
    mid = [abs(k[i + 1]) for i in range(n + 1)]
    return top, mid


def den(n):
    return 2**n * factorial(n) ** 2 * factorial(n + 1)


def conv(a, b):
    result = [0] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            result[i + j] += u * v
    return result


def run(n):
    """[j][k][l] gives [z^k u^l] den(j) P_j(z,u)."""
    top, mid = data(n)
    prefix = [[[1]]]
    for j in range(1, n + 1):
        out = [[0] * (k + 1) for k in range(j + 1)]
        v = [1]
        for d in range(j + 1):  # d = 0 when the last site is empty
            s = j - d
            r = max(0, s - 1)
            if d:
                v = conv(v, [-1, s + 1])
            factor = den(s) // den(r) * (mid if s else top)[d]
            for k, p in enumerate(prefix[r]):
                for i, x in enumerate(conv(p, v)):
                    out[k + d][i] += x * factor
        prefix.append(out)
    return prefix


def growth():
    n = 80
    w = jet(n + 1)[0]
    assert all(4 * abs(w[i + 1]) <= (i + 1) * 2**i * factorial(i) ** 2 for i in range(1, n + 1))
    top, mid = data(n)
    v = [F(1)]
    for k in range(1, n + 1):
        first = F(top[k], 2**k * factorial(k) ** 2)
        shift = F(mid[k] * (k + 1), 2**k * factorial(k) ** 2 * (3 * k - 1))
        last = sum(
            v[k - d]
            * F(mid[d] * (k + 3 * d), 2**d * factorial(d) ** 2 * (3 * d - 1) * comb(k, d) ** 2)
            for d in range(1, k)
        )
        v.append(first + shift + last)
        assert v[k] < (k + 1) ** 3
    print(
        "Growth majorants (base) 1..80, max U_k/(k+1)^3",
        max(x / (j + 1) ** 3 for j, x in enumerate(v) if j),
    )


def tails(n, R, H=65):
    """Absolute activity to the right and error at the cut."""
    top, mid = data(H)
    U = V = F(0)
    for d in range(1, H + 1):
        U += F(mid[d] * R**d * den(n), den(n + d)) * (1 + F(n + d + 1, 3 * d - 1))
        for a in range(1, min(d - 1, n) + 1):
            s = n - a
            v = top if not s else mid
            V += F(abs(v[d] - v[a] * mid[d - a]) * R**d * den(s), den(s + d))
    d = H + 1
    assert H >= n and F((d + 2) ** 5 * R, (d + 1) ** 6) < F(1, 2)
    E = F(2 * 540 * (d + 1) ** 5 * R**d, factorial(d))
    return U + E, V + E


def transform(a, q, n):
    """q^n(1+v)^n a(v/(q(1+v)))."""
    return [
        sum(c * q ** (n - i) * comb(n - i, j - i) for i, c in enumerate(a[: j + 1]))
        for j in range(n + 1)
    ]


def schur(a):
    """Count roots in the unit disk. Every call certifies a strict step."""
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    g = gcd(*a)
    assert g
    a = [x // g for x in a]
    if len(a) == 1:
        return 0
    n = len(a) - 1
    assert abs(a[0]) != abs(a[n])
    flip = abs(a[0]) < abs(a[n])
    if flip:
        a = a[::-1]
    b = [a[0] * u - a[n] * v for u, v in zip(a, a[::-1])]
    assert b[-1] == 0
    c = schur(b[:-1])
    return n - c if flip else c


def circle(P, R):
    n = len(P) - 1
    q = n + 1
    Z = [[x * R**k for x in v] for k, v in enumerate(P)]
    e = [[0] * (2 * n + 1) for _ in range(n + 1)]
    old, new = [2], [2, -1]  # 2*cos(t theta) in x = 2-2*cos(theta)
    for t in range(n + 1):
        c = [0] * (2 * n + 1)
        for k in range(n + 1 - t):
            for i, u in enumerate(conv(Z[k], Z[k + t])):
                c[i] += u
        for k, r in enumerate(old if t else [1]):
            for i, v in enumerate(c):
                e[k][i] += r * v
        tmp = conv([2, -1], new)
        for i, v in enumerate(old):
            tmp[i] -= v
        old, new = new, tmp
    h = [transform(x, q, 2 * n) for x in e]
    g = [transform([x * 4**i for i, x in enumerate(p)], 1, n) for p in zip(*h)]
    low = min(
        F(v, comb(n, i) * comb(2 * n, j) * (den(n) * q**n) ** 2)
        for j, p in enumerate(g)
        for i, v in enumerate(p)
    )
    assert low > F(9, 10000)
    assert schur([p[0] for p in Z]) == 2
    print(
        "Circle, normalized coefficient minimum",
        dec(low, 11),
        "tests",
        len(g) * len(g[0]),
        "roots",
        2,
    )


SAMPLES = (F(3, 5), F(3, 4), F(5, 2), F(3))
SIGNS = (1, -1, -1, 1)


def all_sizes(P):
    n = len(P) - 1
    R = 5
    q = n + 1
    U, V = tails(n, R)
    A = F(sum(abs(v[0]) * R**k for k, v in enumerate(P)), den(n))
    print("Cut, U V A", dec(U, 10), dec(V, 12), dec(A))
    assert n == 28 and U < F(1, 200) and V < F(3, 10**7) and A < 2500
    assert A * V / (1 - U) < F(1, 1000)
    circle(P, R)
    for z, sign, threshold in zip(SAMPLES, SIGNS, (63, 25, 32, 6)):
        coeff = [sum(a[i] * z**k for k, a in enumerate(P) if k >= i) for i in range(n + 1)]
        v = transform(coeff, q, n)
        vals = [x / (den(n) * q**n * comb(n, j)) for j, x in enumerate(v)]
        assert min(sign * x for x in vals) > F(threshold, 1000)
        print("P28", z, dec(min(vals)), dec(max(vals)))
    # First two coefficients and strict JLL lower bound on loop support.
    t = transform([-x for x in P[1]], q, 1)
    s = transform(P[2], q, 2)
    base = den(n) * q
    assert F(13, 5) * base < min(t) <= max(t) < F(68, 25) * base
    v = [1000 * x + base for x in t]
    w = [3 * 10**6 * x * den(n) - y for x, y in zip(s, conv(v, v))]
    assert min(w) > 0
    print("Trace interval and three-loop exclusion OK")


def companion_domain(P):
    """All u in [0,1/29] and all q in [16/11,8/5]."""
    n = len(P) - 1
    A, B, W = 80, 88, 55
    rows = []
    for k, a in enumerate(P):
        p = transform(a, n + 1, n)
        b = [
            sum(
                comb(k, i) * A ** (k - i) * B**i * comb(n - k, j - i)
                for i in range(min(k, j) + 1)
                if j - i <= n - k
            )
            for j in range(n + 1)
        ]
        rows.append([x * y * W ** (n - k) for x in p for y in b])
    denoms = [
        den(n) * (n + 1) ** n * W**n * comb(n, i) * comb(n, j)
        for i in range(n + 1)
        for j in range(n + 1)
    ]
    for h in (1, 2, 3):
        for j in range(1, n + 1):
            rows[j] = [x + y for x, y in zip(rows[j - 1], rows[j])]
        worst = F(-4)
        for j, row in enumerate(rows):
            b = comb(j + h - 1, h - 1)
            selected = j >= (1 if h == 3 else n + 1 - h)
            for x, d in zip(row, denoms):
                assert abs(x) <= 4 * b * d
                if selected:
                    assert 20 * x <= -b * d
                    if x * worst.denominator > worst.numerator * b * d:
                        worst = F(x, b * d)
        print("Prefix divided by (1-z)^h, h", h, "selected max", dec(worst))


def loops(m):
    return 1 if m == 2 else 2 if m <= 4 else 3 if m <= 18 else 4


def make_graph(poly, s, h):
    """Input det(I-tC), diagonal s at the last h sites. Return first column."""
    v = poly[:]
    n = len(v) - 1
    out = []
    for j in range(h):
        for i in range(1, n + 1 - j):
            v[i] += v[i - 1] * s
        out.append(-v[n - j])
    out.extend(-x for x in reversed(v[1 : n - h + 1]))
    return out[::-1]


def graph_check(poly, s, h):
    n = len(poly) - 1
    v = make_graph(poly, s, h)
    assert min(v) > 0 and len(v) == n
    powers = [[1]]
    for _ in range(h):
        powers.append(conv(powers[-1], [1, -s]))
    out = powers[h] + [0] * (n - h)
    for i, z in enumerate(v, 1):
        for j, c in enumerate(powers[min(n - i, h)]):
            out[i + j] -= z * c
    assert out == poly
    return v


def valuation(n, p):
    k = 0
    assert n
    while n % p == 0:
        n //= p
        k += 1
    return k


def least_scale(poly):
    # The bound on the primes follows from 2*lcm(1,...,m)^2 C_m integral.
    y = 1
    for p in range(2, len(poly) + 1):
        if any(p % k == 0 for k in range(2, isqrt(p) + 1)):
            continue
        e = max((valuation(c.denominator, p) + k - 1) // k for k, c in enumerate(poly) if k)
        y *= p**e
    assert all((x * y**i).denominator == 1 for i, x in enumerate(poly))
    return y


def finite_checks(L, prefix):
    print("m, scale, least loop support, integral shift, Perron cut roots")
    for m in range(2, len(L)):
        v = [F(x, L[m][0]) for x in L[m]]
        n = m - 1
        h = loops(m) - 1
        tr = -v[1]
        sq = tr * tr - 2 * (v[2] if n >= 2 else 0)
        assert h * sq < tr * tr <= (h + 1) * sq
        s = tr / (h + 1)
        col = graph_check(v, s, h)
        assert col[0] == s
        y = least_scale(v)
        integral = [int(x * y**i) for i, x in enumerate(v)]
        a = int(s * y + F(1, 2))
        b = graph_check(integral, a, h)
        if m == 3:
            assert (y, a, b) == (8, 21, [20, 120])
            assert graph_check(integral, 31, 1) == [10, 10]
        if m <= len(prefix):
            E = [
                sum(x * m ** (k - i) for i, x in enumerate(p)) for k, p in enumerate(prefix[n])
            ]
            assert E == [x * den(n) for x in v]
        r = 4 if m == 4 else 5
        count = schur([x * r**k * m ** (n - k) for k, x in enumerate(L[m])])
        assert count == min(n, 2)
        samples = list(SAMPLES)
        if m == 3:
            samples[1] = F(4, 5)
        if m > 2:
            for z, sign in zip(samples, SIGNS):
                assert sign * sum(x * (z / m) ** i for i, x in enumerate(v)) > 0
        assert sum(x * F(1, m) ** i for i, x in enumerate(v)) < 0
        if m <= 29:
            print(m, y, h + 1, a, count)
    print("Two independent determinant constructions through", len(prefix))
    print("Companions, integral scales and circles through", len(L) - 1)


def graph48():
    # Unordered diagonal and unordered off-diagonal pairs at loop trace 41.
    pairs = [
        (a, 41 - a, b, 7 - b)
        for a in range(21)
        for b in range(1, 4)
        if a * (41 - a) - b * (7 - b) == 300
    ]
    assert pairs == [(10, 31, 2, 5)]
    assert all(
        a * (41 - a) - b * (r - b) != 300
        for r in range(7)
        for a in range(21)
        for b in range(r + 1)
    )
    assert [48 * x for x in (64, -8 * 41, 300)] == [3072, -15744, 14400]
    assert 8 * 8 - 8 * 41 + 300 == 36
    print("Two-vertex minimizer", pairs[0], "total 48")


def prime_orbits(limit=32):
    """Reduce ordinary matrix powers modulo a single large power of 41."""
    p = 41
    modulus = p ** (2 * limit + 6)

    def mul(a, b):
        return [
            [sum(x * y for x, y in zip(row, col)) % modulus for col in zip(*b)] for row in a
        ]

    def power(a, n):
        y = [[1, 0], [0, 1]]
        while n:
            if n % 2:
                y = mul(y, a)
            a = mul(a, a)
            n //= 2
        return y

    a = [[10, 2], [5, 31]]
    old, t = p, 1
    for j in range(1, limit + 1):
        a = power(a, p)
        v = (a[0][0] + a[1][1]) % modulus
        assert v and valuation(v, p) == j + 1
        w = (-1) ** j * v // p ** (j + 1)
        assert w != t and valuation(abs(w - t), p) == j
        count = (-1) ** j * (v - old) // p**j
        assert count % p**2 == (42 if j == 1 else 1149)
        assert count != 42 * w and valuation(abs(count - 42 * w), p) == j
        old, t = v, w
    print("Signed primitive counts mod 1681, a = 1 / 2..%d" % limit, 42, 1149)


def shift(a):
    # p(x+1)
    h = a.copy()
    for step in range(1, len(h)):
        for i in range(len(h) - 1, step - 1, -1):
            h[i - 1] += h[i]
    return h


def positive_roots(p, level=0):
    s = [x for x in p if x]
    w = sum((x > 0) != (y > 0) for x, y in zip(s, s[1:]))
    if w <= 1:
        return w
    assert level < 90
    b = shift(p)
    c = shift(p[::-1])
    # A rational boundary root, if present, must be simple.
    if not b[0]:
        assert b[1] and c[1]
    return int(not b[0]) + positive_roots(b, level + 1) + positive_roots(c, level + 1)


def census(L):
    print("m, sign at 1, lambda<1, lambda>1, nonreal pairs")
    for m in range(2, len(L)):
        p = L[m]
        assert sum(p)
        a = positive_roots(shift(p))
        b = positive_roots(shift(p[::-1]))
        assert (m - 1 - a - b) % 2 == 0 and a + b <= m - 1
        c = (m - 1 - a - b) // 2
        assert (c > 0) == (m >= 5)
        print(m, "+" if sum(p) > 0 else "-", a, b, c)


# A test of the signed matrix that does not use the interval representation.
def bands(k):
    _, B, K = jet(k + 3)
    a = [1]
    for n in range(1, k + 1):
        a.append(-sum(a[i] * K[n + 1 - i] for i in range(n)))
    assert all(2 * B[n + 1] % (n + 2) == 0 for n in range(k + 1))
    lead = [
        -sum(a[i] * 2 * B[n - i + 1] // (n - i + 2) for i in range(n)) for n in range(k + 1)
    ]
    # first-column generating series a-F for positive rows
    return a, lead


def powers(N, z, k):
    # leading N columns/rows, z=denominator of 1/m, or zero for the limiting pencil
    a, b = bands(k)
    scale = lcm(*(2 * (i + 1) * i * i for i in range(1, N + 1))) * (z or 1)
    wt = [0] + [
        scale // (z or 1) // (2 * (i + 1) * i * i) * ((z - i) if z else 1)
        for i in range(1, N + 1)
    ]
    t = [0] * (k + 1)
    for start in range(1, N + 1):
        state = {start: 1}
        for j in range(k):
            tmp = {}
            for u, v in state.items():
                for c in range(max(1, u - 1), min(N, start + k - j - 1) + 1):
                    tmp[c] = tmp.get(c, 0) + v * wt[u] * (b if u == 1 else a)[c - u + 1]
            state = tmp
            t[j + 1] += state.get(start, 0)
    return [F(t[j], scale**j) for j in range(k + 1)]


def tail(N, k):
    a, _ = bands(k)
    z = [1]
    for i in range(k):
        z = conv(z, [abs(u) for u in a])[: k + 1]
    return F(k * z[k], 2**k * (3 * k - 1) * (N + 1 - k) ** (3 * k - 1))


def interp(vals):
    # values at 0,...,len(vals)-1
    poly = [F(0)] * len(vals)
    v = [1]
    for j in range(len(vals)):
        for i, u in enumerate(v):
            poly[i] += F(vals[0], factorial(j)) * u
        v = conv(v, [-j, 1])
        vals = [a - b for a, b in zip(vals[1:], vals)]
    return poly


def short(x):
    return [x * (3 * x - 12), 13 + 36 * x, -45 - 13 * x, 25]


def weight(N, m, q=short):
    x = F(1, m)
    u = conv(q(x), q(x))
    t = powers(N, m, len(u) - 1)
    t[0] = m - 1
    return sum(x * y for x, y in zip(t, u))


def negative_square(L):
    for m in range(5, 25):
        h = weight(m - 1, m)
        assert h < -F(1, 125)
        # Newton sums directly from the triangular polynomials
        t = [m - 1]
        p = [F(x, L[m][0] * m**k) for k, x in enumerate(L[m])] + [0] * 7
        for j in range(1, 7):
            t.append(-j * p[j] - sum(p[i] * t[j - i] for i in range(1, j)))
        f = short(F(1, m))
        assert h == sum(x * y for x, y in zip(conv(f, f), t))
    N = 24
    v = [max(abs(x), abs(y)) for x, y in zip(short(F(0)), short(F(1, 25)))]
    c = conv(v, v)
    err = sum(c[j] * tail(N, j) for j in range(1, 7))
    assert err < F(19, 1000)
    sample = [weight(N, m) * m**6 for m in range(25, 32)]
    cf = interp(sample)
    bd = [F(x, comb(6, j) * 25 ** (6 - j)) for j, x in enumerate(cf)]
    assert max(bd) < -F(482, 1000)
    for m in (32, 41, 100):
        assert sum(x * (m - 25) ** j for j, x in enumerate(cf)) == weight(N, m) * m**6
    print("Cubic, exact sizes 5..24, maximum", dec(max(weight(m - 1, m) for m in range(5, 25))))
    print("Cubic, normalized polynomial", *[dec(x) for x in bd])
    print("Cubic, omitted walks bound", dec(err, 10))


if __name__ == "__main__":
    growth()
    prefix = run(28)
    all_sizes(prefix[-1])
    companion_domain(prefix[-1])
    L = direct(63)[0]
    finite_checks(L[:30], prefix)
    graph48()
    prime_orbits()
    negative_square(L)
    census(L)
