"""The two limits, the valuation table, and the quadratic residue split.
Original questions by Yuta Shibahara (corcondor). Joint research with AI.
Use Python 3.10+ and python-flint with assertions enabled.
"""

from branches import Branch, derivative, rec
from flint import nmod_poly


def lift_static(B, prec):
    p = B.p
    M = p**prec
    T = nmod_poly([0, 1], M)

    def up(q):
        return nmod_poly(list(map(int, q.coeffs())), M)

    P, Q = map(up, (B.P, B.Q))
    n = 4096
    row = [1]
    for i in range(1, n):
        row.append(
            (-i * (2 * i - 1) * row[-1] - sum(row[j] * row[i - j] for j in range(1, i)))
            % M
        )
    a = nmod_poly(row, M)
    for j in range(1, prec):
        A = a - (P * Q.inverse_series_trunc(n)).truncate(n)
        digits = list(map(int, A.coeffs()))
        assert all(not x % p**j for x in digits)
        r, s = rec(nmod_poly([x // p**j for x in digits], p), n)
        print("digit", j + 1, r.degree(), s.degree())
        P, Q = P * up(s) + p**j * up(r) * Q, Q * up(s)
        U = P * Q + 2 * T * (P.derivative() * Q - P * Q.derivative())
        u, v = derivative(U, Q * Q)
        err = (P * Q - P * P - T * U) * v - T * T * u * Q**2
        assert all(not int(x) % p ** (j + 1) for x in err.coeffs())
    assert not err
    F = (Q - P) ** 2 * U
    assert not int(F[0])
    return F // T, P**3 * Q


def section_cycle(pair, p, e):
    from math import comb

    g, d = pair
    n = d**e
    mul = d ** (p - e)
    q = d**p

    def L(a):
        return nmod_poly([int(a[j]) for j in range(0, len(a), p)], p**e)

    g *= d ** (e - 1)
    cache = []
    for j in range(e + 4):
        if g in cache:
            k = cache.index(g)
            print("mod p^e return", j, "from", k, "period", j - k)
            return [(v, n) for v in cache], k, j - k
        cache.append(g)
        row = g * mul
        g = d * 0
        for i in range(1, e + 1):
            if i > 1:
                row *= q
            g += (-1) ** (i - 1) * comb(e, i) * d ** (e - i) * L(row)
    raise AssertionError("no return")


def f(n):
    return 2 * n * n * (n + 1)


def seed(p, m, M):
    # beta=(W^2 V' - V^2/2)/x, V=W W'. K=W^3/x^2.
    w = [0, 1]
    v = [0]
    sq = [0, 0]
    beta = [0]
    K = [0]
    half = (M + 1) // 2
    for j in range(1, m + 1):
        if j > 1:
            w.append(sum((1 - 2 * i) * w[j - i] * v[i] for i in range(1, j)) % M)
        sq.append(sum(w[j + 1 - i] * w[i] for i in range(1, j + 1)) % M)
        v.append((j + 1) * half * sq[j + 1] % M)
        beta.append(
            sum(
                2 * i * v[i] * sq[j + 2 - i] - v[i] * v[j + 1 - i]
                for i in range(1, j + 1)
            )
            * half
            % M
        )
        K.append(sum(sq[j + 2 - i] * w[i] for i in range(1, j + 1)) % M)
    return beta, K


def h1():
    p = 37
    M = p**3
    beta, K = seed(p, p * (p - 1), M)
    vals = []
    for b in [17, *range(28, 37)]:
        m = b * p
        z = [1]
        for j in range(1, m):
            v = sum(z[i] * K[j - i] for i in range(j))
            k = m - j
            z.append(
                (
                    v
                    * (f(k) // (p if j % p == 0 else 1))
                    * pow(j if j % p else j // p, -1, M)
                )
                % M
            )
        val = (m + 1) * sum(z[i] * beta[m - i] for i in range(m)) % M
        assert not val % p and val % p**2
        vals.append((b, val // p % p, val // p**2))
    print(vals)
    assert [e[1] for e in vals] == [17, 17, 15, 20, 18, 9, 27, 6, 33, 9]


def two_digits(p):
    B = Branch(p)
    M = p * p
    g = lift_static(B, 2)
    C, e, l = section_cycle(g, p, 2)
    assert e == 2 and l == (1 if p == 37 else 2)
    Q, P = (nmod_poly(list(map(int, z.coeffs())), M) for z in (B.Q, B.P))
    s = (Q * P.inverse_series_trunc(M)).truncate(M)
    v = ((s * s).truncate(M) ** p).truncate(M)
    tab = []
    for h in range(1, 4):
        a, b = C[h - 1]
        y = (a * b.inverse_series_trunc(M)).truncate(M)
        out = []
        for i in range(1, p):
            y = (y * v).truncate(M)
            out.append(int(y[i * p]) * pow(10, -1, M) % M)
        tab.append(out)
        lost = [i + 1 for i, x in enumerate(out) if not x % p]
        print("a =", h, "first digit zero at", lost)
        want = [17, *range(28, 37)] if p == 37 else ([33, 34, 38, 78] if h == 2 else [])
        assert lost == want
        if h > 1:
            print("S mod p^2", out)
            assert all(out)
            assert [out[k - 1] // p for k in lost] == (
                [5, 28, 31, 1, 1, 10, 29, 10, 32, 11]
                if p == 37
                else ([53, 2, 33, 29] if h == 2 else [])
            )
    if p == 37:
        assert tab[1] == tab[2] and tab[1][0] == 1111
    else:
        _, v, w = tab
        assert [i + 1 for i in range(p - 1) if v[i] % p == w[i] % p] == [12]
        assert (v[11], w[11]) == (812, 3814)


def split():
    p = 79
    prec = 3
    M = p**prec
    B = Branch(p)
    T = nmod_poly([0, 1], M)
    F = lift_static(B, prec)
    C, e, d = section_cycle(F, p, prec)
    assert e == prec and d == 2

    def teich(c, d):
        x, y = 2, -c
        for i in range(2, p ** (prec - 1) + 1):
            x, y = y, (-c * y - d * x) % M
        return T**2 - y * T + pow(d, p ** (prec - 1), M)

    Ds = [teich(*cd) for cd in [(46, 63), (48, 41), (28, 49)]]
    print("poles", Ds)
    G = C[4][0] - C[3][0]
    H = C[4][1]
    assert H == C[3][1]

    def solve(rows):
        n = len(rows)
        for i in range(n):
            for j in range(i, n):
                if rows[j][i] % p:
                    break
            rows[i], rows[j] = rows[j], rows[i]
            q = pow(rows[i][i], -1, M)
            rows[i] = [x * q % M for x in rows[i]]
            for j in range(n):
                if j == i:
                    continue
                rows[j] = [(x - y * rows[j][i]) % M for x, y in zip(rows[j], rows[i])]
        return [row[-1] for row in rows]

    R = Ds[0] * Ds[1] * Ds[2]
    V = [T * H * (R // d) for d in Ds]
    rhs = G * R
    rows = [[int(z[i]) for z in V + [rhs]] for i in range(1, 4)]

    a = solve(rows)
    print("weights", a)
    assert sum([s * v for s, v in zip(a, V)], T * 0) == rhs
    P, Q = (nmod_poly(list(map(int, z.coeffs())), M) for z in (B.P, B.Q))
    n = 12 * p * p + 1
    W = (Q * P.inverse_series_trunc(n)).truncate(n)
    W = (W * W).truncate(n)

    def pow_trunc(a, n, k):
        z = a**0
        while n:
            if n % 2:
                z = (z * a).truncate(k)
            n //= 2
            if n:
                a = (a * a).truncate(k)
        return z

    for k in [1, 12]:
        m = p * p * k
        x = pow_trunc(W, m, m + 1)
        Z = [
            (T * s * pow(10, -1, M) * z.inverse_series_trunc(m + 1)).truncate(m + 1)
            for z, s in zip(Ds, a)
        ]
        vals = [int((z * x)[m]) for z in Z]
        print("pieces", k, vals, [divmod(v, p * p) for v in vals])
        for f in [sum(vals), sum(vals[:2]), vals[2]]:
            print("digits", f % p, f // p % p, f // p**2 % p)
        out = []
        for h in [3, 4, 5, 6]:
            x0, y0 = C[h - 2]
            row = (x0 * y0.inverse_series_trunc(m + 1)).truncate(m + 1)
            out.append(int((row * x)[m]) * pow(10, -1, M) % M)
        print("original", out)
        assert (out[3] - out[2] - sum(vals)) % M == 0
        assert out[2:] == ([369643, 164716] if k == 1 else [265936, 25776])
        if k == 12:
            assert vals == [145963, 428999, 170956]
        assert out[0] == out[2] and out[1] == out[3]


if __name__ == "__main__":
    assert __debug__
    for prime in (37, 79):
        two_digits(prime)
    h1()
    split()
