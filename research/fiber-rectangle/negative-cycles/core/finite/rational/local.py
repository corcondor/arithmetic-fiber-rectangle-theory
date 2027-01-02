"""The ordinary rows and the six layers on the m+1 side.
Original questions by Yuta Shibahara (corcondor). Joint research with AI.
Use Python 3.10+ and python-flint with assertions enabled.
"""

from flint import nmod_poly
from branches import Branch, derivative, rec, reduce_pair
from limits import seed, f


p = 79


def ordinary():
    M = p * p
    beta, K = seed(p, 2 * p, M)

    def one(m):
        z = [1]
        for j in range(1, max(m, p + 1)):
            val = sum(p ** ((j - 1) // p - i // p) * z[i] * K[j - i] for i in range(j))
            z.append(f(m - j) * val * pow(j if j % p else 1, -1, M) % M)
        denominator = z[(m // p) * p]
        assert denominator % p
        num = sum(p ** (m // p - i // p) * z[i] * beta[m - i] for i in range(m)) % M
        return num * pow(denominator, -1, M) % M, z[p] % p

    data = [one(r) for r in range(1, p - 1)]
    assert all(s for v, s in data)
    rows = [r for r, (v, s) in enumerate(data, 1) if not v % p]
    product = 1
    for v, s in data:
        product = product * s % p
    print("ordinary unit product", product, "exceptions", rows)
    assert rows == [24]
    u, s = data[23]
    v, s1 = one(24 + p)
    assert s1 == s
    assert (s, u, v) == (34, 4 * p, 35 * p)
    assert (4 + 31 * 33) % p == 0
    print("ordinary row 24", s, u, v, "unique possible residue", 24 + 33 * p)


def jet(b, c, hg, L):
    B = [(2, 0, 0)]
    for j in range(1, p):
        k = pow(j, -1, p)
        B.append((2 * b * k % p, 2 * (j - b) * k * k % p, 2 * (b - j) * k * k * k % p))
    v = [1]
    w = [0]
    z = [0]
    a = []
    d = []
    for j in range(1, b + L * p + 1):
        u0 = sum(hg[j - i] * v[i] for i in range(j)) % p
        u1 = sum(hg[j - i] * w[i] for i in range(j)) % p
        u2 = sum(hg[j - i] * z[i] for i in range(j)) % p
        if j % p == 0:
            a.append((2 * b * u0 % p, 2 * b * u1 % p, 2 * b * u2 % p))
        if j % p == b:
            d.append(
                tuple(sum(c[j - i] * x[i] for i in range(j)) % p for x in (v, w, z))
            )
        r0, r1, r2 = B[j % p]
        v.append(r0 * u0 % p)
        w.append((r0 * u1 + r1 * u0) % p)
        z.append((r0 * u2 + r1 * u1 + r2 * u0) % p)
    if not L:
        return (d[0][0],)
    assert a[0][0] == (2 * b * (hg[p] - hg[1])) % p != 0
    s = pow(a[0][0], -1, p)
    ans = [d[0][0], (d[0][1] + s * d[1][0]) % p]
    if L == 2:
        assert d[2]
        r1 = a[0][1] + s * a[1][0]
        ans.append((d[0][2] + s * d[1][1] + s * s * (d[2][0] - r1 * d[1][0])) % p)
    return ans


def six():
    B = Branch(p)
    C, H = [B.cycle(-1, rhs)[0][1:] for rhs in ("seed", "kernel")]
    expected = [
        [(71, [0, 16, 33])],
        [(32, [0, 0, 78])],
        [(37, [0, 8, 60]), (74, [0, 73, 5]), (75, [0, 54, 74])],
        [],
        [(60, [0, 33, 61])],
        [],
    ]
    for h, (u, v) in enumerate(zip(C, H), 1):
        c, hg = [B.extract(row, 3 * p) for row in (u, v)]
        assert hg[p] != hg[1]
        s = [
            (b, list(jet(b, c, hg, 2))) for b in range(1, p) if not jet(b, c, hg, 0)[0]
        ]
        assert s == expected[h - 1]
        print("layer", h, s)


def lift(p, tau=-1):
    pp = p * p
    T = nmod_poly([0, 1], pp)

    def embed(a):
        return nmod_poly(list(map(int, a.coeffs())), pp)

    def divide(a):
        row = list(map(int, a.coeffs()))
        assert all(not x % p for x in row)
        return nmod_poly([x // p for x in row], p)

    def restore(G, H, R, S):
        return G * embed(S) + p * H * embed(R), H * embed(S)

    def delta(a):
        return T * a.derivative()

    def newton(P, Q):
        U = P * Q + 2 * (delta(P) * Q - P * delta(Q))
        a, b = derivative(U, Q * Q)
        return (P * Q - P * P - T * U) * b - T * T * a * Q**2

    def getA():
        P, Q = map(embed, (B.P, B.Q))
        n = 2048
        row = [1]
        for j in range(1, n):
            row.append(
                (
                    -j * (2 * j - 1) * row[-1]
                    - sum(row[i] * row[j - i] for i in range(1, j))
                )
                % pp
            )
        val = (P * Q.inverse_series_trunc(n)).truncate(n)
        A = divide(nmod_poly(row, pp) - val)
        r, s = rec(A, n)
        print("lift a correction degrees", r.degree(), s.degree())
        G, H = restore(P, Q, r, s)
        assert not newton(G, H)
        return G, H, s

    def V(P, Q, tau, rhs):
        A = P * Q
        L = delta(P) * Q - P * delta(Q)
        U = A + 2 * L
        w = T * U**3
        x = P**4 * Q**2 + 2 * tau * (2 * tau + 1) * w
        y = 2 * T * A * (U * delta(A) - A * delta(U) + (3 * tau + 1) * U**2)
        z = 2 * T * A**2 * U
        if rhs == "seed":
            w = -(U * L * P * Q + ((Q - P) ** 2 // T) * P**2 * Q**2 * pow(2, -1, pp))
            if tau == -1:
                w *= T * P**2
                x, y, z = x * Q**2, y * Q**2, z * Q**2
        return x, y, z, w

    def residual(row, G, H):
        x, y, z, w = row
        a, b = derivative(G, H)
        c, d = derivative(T * a, b)
        return (
            w * H * b * d - x * G * b * d - y * T * a * H * d - z * T * c * H * b,
            H * b * d,
        )

    def unroll(p, co, n, w):
        x, y, z = co[:3]
        tab = [
            (int(x[i]), int(y[i]), int(z[i])) for i in range(1, max(map(len, co[:3])))
        ]
        inv = pow(int(x[0]), -1, p)
        row = []
        for j in range(n):
            s = int(w[j])
            for k, (u, v, w2) in enumerate(tab[:j], 1):
                i = j - k
                s -= (u + i * (v + i * w2)) * row[i]
            row.append(s * inv % p)
        return nmod_poly(row, p)

    def one(tau, rhs):
        print("case", tau, rhs)
        F, H = B.solve(tau, rhs)
        G, H = map(embed, reduce_pair(F * B.A, H * B.U))
        row = V(P, Q, tau, rhs)
        a, b = residual(row, G, H)
        n = 8192
        w = (
            divide(a)
            * (
                nmod_poly(list(map(int, b.coeffs())), p)
                * unit ** (8 if rhs == "seed" and tau == -1 else 6)
            ).inverse_series_trunc(n)
        ).truncate(n)
        co = B.equation(tau, rhs)
        val = unroll(p, co, n, w)
        r, s = rec(val, n)
        print("lift response", r.degree(), s.degree())
        g, h = restore(G, H, r, s)
        assert not residual(row, g, h)[0]
        U = P * Q + 2 * (delta(P) * Q - P * delta(Q))
        print("input", (g * U).degree(), (h * P * Q).degree())
        return g * U, h * P * Q

    B = Branch(p)
    P, Q, unit = getA()
    return [(one(tau, rhs)) for rhs in ("kernel", "seed")]


def exactcycle(pair, p, max_steps=26):
    g, d = pair
    n = d**2
    mul1 = d ** (p - 2)
    mul2 = mul1 * d**p

    def L(a):
        return nmod_poly([int(a[j]) for j in range(0, len(a), p)], p * p)

    g *= d
    cache = []
    for j in range(max_steps):
        if g in cache:
            k = cache.index(g)
            print("mod p^2 return", j, "from", k, "period", j - k)
            return [(v, n) for v in cache], k, j - k
        cache.append(g)
        g = 2 * d * L(g * mul1) - L(g * mul2)
    raise AssertionError("no return")


def corrected():
    p = 79
    pp = p * p
    b = 32
    k = b * p
    B = Branch(p)
    pairs = lift(p)
    cycles = [exactcycle(z, p) for z in pairs]
    Q, P = (nmod_poly(list(map(int, z.coeffs())), pp) for z in (B.Q, B.P))
    f = (Q * P.inverse_series_trunc(k + 1)).truncate(k + 1)
    f = (f * f).truncate(k + 1)
    fp = (f**p).truncate(k + 1)

    def section2(a, d):
        # n divisible by p. Here h>=2 and the state is taken after h-1 sections.
        g = (a * d.inverse_series_trunc(k + 1)).truncate(k + 1)
        row = [0] * (k + 1)
        for i in range(1, b + 1):
            g = (g * fp).truncate(k + 1)
            row[p * i] = int(g[p * i])
        r = nmod_poly(
            [
                int(z) % p
                for z in (a * d.inverse_series_trunc(k + 1)).truncate(k + 1).coeffs()
            ],
            p,
        )
        v = nmod_poly([int(z) % p for z in f.coeffs()], p)
        for i in range(1, k + 1):
            r = (r * v).truncate(k + 1)
            if i % p:
                row[i] = int(r[i])
            else:
                assert row[i] % p == int(r[i])
        return row

    def val(H, C):
        V = [1]
        for j in range(1, k):
            if j % p:
                u = sum(H[j - i] * V[i] for i in range(0, j, p)) % p
                V.append(2 * p * b * u * pow(j, -1, p) % pp)
            else:
                u = sum(H[j - i] * V[i] for i in range(j)) % pp
                V.append(2 * b * u * pow(j // p, -1, pp) % pp)
        result = sum(C[k - j] * v for j, v in enumerate(V)) % pp
        print("F(0)", result, divmod(result, p))
        return result

    def rowat(tr, j):
        states, k, d = tr
        if j >= len(states):
            j = k + (j - k) % d
        return section2(*states[j])

    assert [(k, d) for _, k, d in cycles] == [(2, 6), (2, 6)]
    for h in [2, 8, 14]:
        print("h", h)
        assert val(*(rowat(z, h - 1) for z in cycles)) == 61 * p


if __name__ == "__main__":
    assert __debug__
    ordinary()
    six()
    corrected()
