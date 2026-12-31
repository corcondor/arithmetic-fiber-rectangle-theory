"""Exact jets for the six progressions requiring at least three digits.
Original questions by Yuta Shibahara (corcondor). Joint research with AI.
Use Python 3.10+ and python-flint with assertions enabled.
"""

from digits import LiftedDigits, conv, fourth_pair, states
from branches import Branch, derivative, reduce_pair, section, rec
from flint import nmod_poly

p = 79


def digit_r(B, row, d):
    p = B.p
    a, b = row
    a *= B.Q ** (2 * d)
    b *= B.P ** (2 * d)
    g = a * b ** (p - 1)
    return reduce_pair(nmod_poly([int(g[i]) for i in range(d, len(g), p)], p), b)


def terminal(B, n, j=2):
    p = B.p
    h = B.cycle(0, "kernel")[0][j]
    C = B.cycle(0, "seed")[0][j]
    a, b = reduce_pair(h[0] * B.A, h[1] * B.U)
    for _ in range(p - 2):
        num, den = derivative(a, b)
        a, b = reduce_pair(B.t * B.A * num, B.U * den)
    row = reduce_pair(a * C[0], b * C[1])
    print("weighted last degrees", row[0].degree(), row[1].degree())
    G = B.extract(row, n)
    K = B.extract(h, n)
    V = B.extract(C, n)
    for k in range(n):
        assert (
            G[k]
            == sum(K[j] * V[k - j] * pow(j, -1, p) for j in range(1, k) if j % p) % p
        )
    return row


def rows(B, entry2, d0, n):
    f = LiftedDigits(B, 2)
    st = f.step(entry2, d0)
    out = [0] * (n * p)
    for d in range(p):
        out[d::p] = f.read(f.step(st, d), n)
    return out


def make_arrays(B, base, tab, triples, n):
    h2, c2 = tab[2]
    h3, c3 = tab[3]
    F = LiftedDigits(B, 3)
    h = rows(B, h2, 0, n)
    hh = F.read(F.step(F.step(h3, 0), 0), n)
    assert [v % (p * p) for v in hh] == h[::p]
    a1, c1 = [section(*section(*q[1])) for q in base]
    g1 = B.extract(digit_r(B, digit_r(B, a1, 0), 0), n)
    Z = terminal(B, p + 30)
    recs = []
    for b0, b1, c in triples:
        T = rows(B, c2, b0, n)
        C = F.read(F.step(F.step(c3, b0), b1), n)
        assert [v % (p * p) for v in C] == T[b1::p]
        G = B.extract(digit_r(B, digit_r(B, c1, b0), b1), n)
        U = B.extract(digit_r(B, digit_r(B, Z, b0), b1), n)
        recs.append((T, C, G, U))
        print("triple", b0, b1, c, C[:5], G[:5], U[:5])
    return h, hh, g1, recs


def newton_digit(B):
    n = 1024
    N = p * p
    row = [1]
    for j in range(1, n):
        row.append(
            (-j * (2 * j - 1) * row[-1] - sum(row[i] * row[j - i] for i in range(1, j)))
            % N
        )
    P, Q = [conv(q, N) for q in (B.P, B.Q)]
    residual = nmod_poly(row, N) - (P * Q.inverse_series_trunc(n)).truncate(n)
    assert not conv(residual, p)
    r, s = rec(nmod_poly([int(x) // p for x in residual.coeffs()], p), n)
    G, H = P * conv(s, N) + p * Q * conv(r, N), Q * conv(s, N)
    t = conv(B.t, N)
    U = G * H + 2 * t * (G.derivative() * H - G * H.derivative())
    a, b = derivative(U, H**2)
    assert not ((G * H - G * G - t * U) * b - t * t * a * H**2)
    return reduce_pair(-2 * r * B.Q, s * B.P)


def delta_c(B, k0, k1, n):
    r, s = newton_digit(B)
    g, h = B.solve(0, "seed")
    pair = section(*section(*reduce_pair(r * g, s * h)))
    return B.extract(digit_r(B, digit_r(B, pair, k0), k1), n)


def first_units(B, k0, k1, n):
    Y = terminal(B, p + 2, 1)
    return B.extract(digit_r(B, digit_r(B, digit_r(B, Y, 0), k0), k1), n)


def second_units(B, base, b0, n):
    F = LiftedDigits(B, 2)
    N = p**2
    P, Q, t = F.P, F.Q, F.t
    A = P * Q
    U = A + 2 * t * (P.derivative() * Q - P * Q.derivative())

    def table(init, d, inverse=False):
        D, k, (a, b) = F.step(init, d)
        if inverse:
            s = pow(d, -1, N)
            a, b = a * s, b * s - p * s * s * a
        H = D**k
        v, _ = derivative(b * A, H * U)
        return a * H * U**2 + t * v, (H * U) ** 2

    out = P * 0
    den = None
    for i in range(1, p):
        a, r = table(base[0], i, True)
        b, s = table(base[1], (b0 - i) % p)
        out += A * a * b * (t * P**2 if i > b0 else Q**2)
        if den is None:
            den = r * s * Q**2 * U
        else:
            assert den == r * s * Q**2 * U
    st = F.init((out, den))
    vals = [0] * (p * n)
    for d in range(p):
        vals[d::p] = F.read(F.step(st, d), n)
    return vals


def collect(B, tab, b0, b1, n):
    # tab contains base 2 digits of H and C, plus their variations
    def cells(base, v, k0, k1):
        f = LiftedDigits(B, v)
        u = f.step(base, k0)
        return f.read(f.step(u, k1), n)

    def allcells(base, v, k0):
        if v == 1:
            D, k, X = base
            base = conv(D, p), k, [conv(X[0], p)]
        f = LiftedDigits(B, v)
        u = f.step(base, k0)
        result = [0] * (n * p)
        for i in range(p):
            result[i::p] = f.read(f.step(u, i), n)
        return result

    h4 = cells(tab[4][0], 4, 0, 0)
    c4 = cells(tab[4][1], 4, b0, b1)
    d = delta_c(B, b0, b1, n)
    c4 = [(z + p**3 * b0 * x) % p**4 for z, x in zip(c4, d)]
    h2 = cells(tab[5][0], 2, 0, 0)
    c2 = cells(tab[5][1], 2, b0, b1)
    print("fourth", h4[:6], c4[:6])
    h3 = allcells(tab[3][0], 3, 0)
    c3 = allcells(tab[3][1], 3, b0)
    h1 = allcells(tab[5][0], 1, 0)
    c1 = allcells(tab[5][1], 1, b0)
    assert [v % p**3 for v in h4] == h3[::p]
    assert [v % p**3 for v in c4] == c3[b1::p]
    assert [v % p for v in h2] == h1[::p]
    assert [v % p for v in c2] == c1[b1::p]
    f = first_units(B, b0, b1, n)
    s = second_units(B, tab[2], b0, n)
    return (h4, c4, h2, c2, h3, c3, h1, c1, f, s)


def test_at(A, triple, row, q):
    h, hh, g1 = A
    T, C, G, U = row
    b0, b1, c = triple
    p = 79
    P = p * p
    N = p**3
    r = b0 + p * b1
    m = P * (r + P * (c + p * q))
    assert 0 <= q <= 2
    power = 2 * (m // P) ** 2 * (m + 1)
    n = b1 + p * (c + p * q)
    H = h[: n + 1]
    Tail = T[: n + 1]
    for j in range(c + p * q + 1):
        H[p * j] = (hh[j] + m * g1[j]) % N
        Tail[p * j + b1] = (C[j] + m * G[j] + P * power * U[j]) % N
    # Keep the p^floor(j/P) multiple of the prefix at each retained site j.
    return evaluate(q, H, Tail, p, N, n, P, power, m)


def evaluate(q, H, Tail, p, N, n, P, power, m):
    V = [0] * (n + 1)
    V[0] = 1
    A = [0] * (n + 1)

    def solve(l, u):
        if u - l <= 32:
            for j in range(l, u):
                if j % P:
                    z = pow(j, -1, N) * p if j % p else pow(j // p, -1, N)
                    V[j] = (z * power * A[j]) % N
                for k in range(j + 1, u):
                    A[k] += V[j] * H[k - j]
            return
        v = (l + u) // 2
        solve(l, v)
        z = nmod_poly(V[l:v], N) * nmod_poly(H[: u - l], N)
        for i in range(v, u):
            A[i] += int(z[i - l])
        solve(v, u)

    for i in range(q + 1):
        l = i * P
        end = min(n + 1, l + P)
        if i:
            for a in range(i):
                j = a * P
                z = nmod_poly(V[j : j + P], N) * nmod_poly(H[: end - j], N)
                for k in range(l + 1, end):
                    A[k] += p ** (i - a) * int(z[k - j])
                V[l] += (p ** (i - 1 - a) * power * int(z[l - j]) * pow(i, -1, N)) % N
            V[l] %= N
            assert V[l] % p
        solve(l, end)
    F = sum(p ** (q - i // P) * v * Tail[n - i] for i, v in enumerate(V)) % N
    # The final selected term at q*p^5 must be restored to its full weight.
    r = m - q * p**5
    assert r % P == 0 and power % p
    endpoint_ratio = 2 * (r // P) ** 2 * (r + 1) * pow(power, -1, N) % N
    assert endpoint_ratio % (p**3) == 1
    den = V[q * P] * endpoint_ratio % N
    normalized = F * pow(den, -1, N) % N
    # This shortcut is valid for these samples since the four-digit targets
    # vanish modulo p. In general use den including the endpoint ratio.
    assert normalized == F * pow(V[q * P], -1, N) % N
    return normalized, den


def test_four(A, triple, q):
    hh, C, g1, G, h, T, hm, cm, U, uu = A
    b0, b1, c = triple
    p = 79
    P = p * p
    N = p**4
    r = b0 + p * b1
    m = P * (r + P * (c + p * q))
    assert 0 <= q <= 2
    power = 2 * (m // P) ** 2 * (m + 1)
    n = b1 + p * (c + p * q)
    H = [(h[j] + m * hm[j]) % N for j in range(n + 1)]
    Tail = [(T[j] + m * cm[j] + P * power * uu[j]) % N for j in range(n + 1)]
    for j in range(c + p * q + 1):
        H[p * j] = (hh[j] + m * g1[j]) % N
        Tail[p * j + b1] = (
            C[j] + m * G[j] + P * power * uu[p * j + b1] + p**3 * power * U[j]
        ) % N
    return evaluate(q, H, Tail, p, N, n, P, power, m)


triples = [
    (49, 42, 48),
    (61, 52, 65),
    (26, 73, 64),
    (78, 5, 20),
    (78, 48, 76),
    (78, 62, 39),
    (1, 0, 0),
    (7, 0, 0),
    (3, 1, 0),
    (4, 14, 16),
    (3, 41, 15),
]


def quadratic(vals, e):
    print("normalized and denominator", vals)
    assert all(not v[0] % p**e for v in vals)
    a, b, c = [v[0] // p**e for v in vals]
    z = (c - 2 * b + a) * 40 % 79
    y = (b - a - z) % p
    assert z
    roots = [q for q in range(p) if (a + q * y + z * q * q) % p == 0]
    print("quadratic", a, y, z, "roots", roots)
    return (a, y, z), roots


def main():
    B = Branch(p)
    base = fourth_pair(B)
    tab = states(B, base)
    aux = [(x, tuple(conv(u, p) for u in v)) for x, v in base]
    h, hh, g1, recs = make_arrays(B, aux, tab, triples, 225)
    rows = []
    for i, (triple, entry) in enumerate(zip(triples, recs)):
        vals = [
            test_at((h, hh, g1), triple, entry, q) for q in range(3 if i < 2 else 1)
        ]
        rows.append(vals[0][0])
        print("third", triple, vals)
        if i < 2:
            assert (
                quadratic(vals, 2) == [((23, 44, 72), [10, 64]), ((69, 17, 3), [])][i]
            )
    assert rows == [
        143543,
        430629,
        0,
        199712,
        137302,
        280845,
        152234,
        84239,
        213271,
        404322,
        215828,
    ]
    series = collect(B, tab, 26, 73, 225)
    assert [x % p for x in series[-1][73::p]] == recs[2][3]
    fourth = [test_four(series, triples[2], q) for q in range(3)]
    assert quadratic(fourth, 3) == ((50, 5, 72), [])
    for b1, expected in enumerate([2995782, 20959980]):
        check = collect(B, tab, 26, b1, 1)
        value, den = test_four(check, (26, b1, 0), 0)
        assert den == 1 and value == expected
        print("fourth direct comparison", (26 + p * b1) * p**2, value)
    print("p-adic zeros at heights up to two", 1 + 1 + 52 + 5419 + 181 + 2)


if __name__ == "__main__":
    assert __debug__
    main()
