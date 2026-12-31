"""Rational lifting and coefficient extraction through the fourth digit.
Original questions by Yuta Shibahara (corcondor). Joint research with AI.
Use Python 3.10+ and python-flint with assertions enabled.
"""

from branches import derivative, reduce_pair, rec
from flint import nmod_poly


def conv(poly, N):
    return nmod_poly([int(v) % N for v in poly.coeffs()], N)


def fourth_pair(B):
    p = B.p
    pp = p**4
    T = nmod_poly([0, 1], pp)

    def embed(a):
        return nmod_poly(list(map(int, a.coeffs())), pp)

    def divide(a, i):
        row = list(map(int, a.coeffs()))
        assert all(not x % p**i for x in row)
        return nmod_poly([x // p**i for x in row], p)

    def delta(a):
        return T * a.derivative()

    def getA():
        P, Q = map(embed, (B.P, B.Q))
        n = 4096
        row = [1]
        for j in range(1, n):
            row.append(
                (
                    -j * (2 * j - 1) * row[-1]
                    - sum(row[i] * row[j - i] for i in range(1, j))
                )
                % pp
            )
        for j in [1, 2, 3]:
            a = nmod_poly(row, pp) - (P * Q.inverse_series_trunc(n)).truncate(n)
            r, s = rec(divide(a, j), n)
            print("Newton digit", j, r.degree(), s.degree())
            P, Q = P * embed(s) + p**j * Q * embed(r), Q * embed(s)
        U = P * Q + 2 * (delta(P) * Q - P * delta(Q))
        n, d = derivative(U, Q * Q)
        assert not ((P * Q - P * P - T * U) * d - T * T * n * Q**2)
        return P, Q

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
        T = nmod_poly([0, 1], x.modulus())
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

    P, Q = getA()
    U = P * Q + 2 * (delta(P) * Q - P * delta(Q))

    def solve(u, v, co, tag):
        n = 16384
        w = (u * v.inverse_series_trunc(n)).truncate(n)
        val = unroll(p, co, n, w)
        a, b = rec(val, n)
        print(tag, a.degree(), b.degree())
        return a, b

    def one(rhs):
        print("case", rhs)
        F, H = B.solve(0, rhs)
        G, H = reduce_pair(F * B.A, H * B.U)
        x, y, z, w = co = B.equation(0, rhs)
        t = B.t
        r, s = derivative(G, H)
        c = 3 if rhs == "kernel" else 1
        d = 2 if rhs == "kernel" else 1
        num = -2 * t * B.U**2 * (c * t * B.A * r * H + d * B.U * G * s)
        den = s * H
        f, h = solve(num, den, co, "variation")
        assert not residual((x * den, y * den, z * den, num), f, h)[0]

        G, H = map(embed, (G, H))
        row = V(P, Q, 0, rhs)
        for i in [1, 2, 3]:
            a, b = residual(row, G, H)
            u, v = divide(a, i), divide(b, 0)
            aux = divide(Q, 0) // B.Q
            r, s = solve(u, v * aux**6, co, "lift")
            G, H = G * embed(s) + p**i * H * embed(r), H * embed(s)
        assert not residual(row, G, H)[0]
        print("input", (G * U).degree(), (H * P * Q).degree())
        # Lift the ordinary response in the equation for the perturbation.
        A = P * Q
        r, s = derivative(G, H)
        num = -2 * T * U**2 * (c * T * A * r * H + d * U * G * s)
        den = s * H
        lhs = (row[0] * den, row[1] * den, row[2] * den, num)
        f, h = map(embed, (f, h))
        a, b = residual(lhs, f, h)
        z, y = solve(
            divide(a, 1), divide(b, 0) * divide(den, 0) * aux**6, co, "variation digit"
        )
        f, h = f * embed(y) + p * h * embed(z), h * embed(y)
        assert not divide(residual(lhs, f, h)[0], 1)
        return (G * U, H * P * Q), (conv(f * U, p**2), conv(h * P * Q, p**2))

    return [one(rhs) for rhs in ("kernel", "seed")]


def reduce_ring(a, b):
    q, r = divmod(a, b)
    assert not r
    return q


class LiftedDigits:
    """Numerator jets A_j of sum binom(n,j) A_j(t) R(t)^n under residue."""

    def __init__(self, B, power):
        self.p = p = B.p
        self.e = e = power
        self.N = N = p**e
        self.P, self.Q = (conv(v, N) for v in (B.P, B.Q))
        self.t = conv(B.t, N)
        from math import comb

        self.comb = comb

    def init(self, pair):
        p = self.p
        a, b = (conv(v, self.N) for v in pair)
        # Extend D to contain all factors of the reduction of b.
        D = self.P * self.Q
        need = 1
        for f, m in conv(b, p).factor()[1]:
            if D.degree() and conv(D, p) % f:
                D *= conv(f, self.N)
            need = max(need, m)
        h = (self.e * need + p - 1) // p
        u = D ** (p * h)
        z = reduce_ring(u, b) * a
        print("degree", b.degree(), "radical", D.degree(), "power", h)
        return (D, p * h, [z] + [z * 0 for _ in range(self.e - 1)])

    def step(self, state, d):
        p, e, N = self.p, self.e, self.N
        D, k, X = state
        A, B = self.P, self.Q
        c = self.comb
        extent = (d + p * (e - 1)) * 2
        r = (2 * (p * e - 1) + k + p - 1) // p
        h = D**r
        y = reduce_ring(D ** (r * p - k), A**extent)
        h0 = h**p
        Z = []
        for i in range(e):
            n = d + i * p
            x = sum((c(n, j) * u for j, u in enumerate(X)), 0 * A)
            g = x * y * A ** (extent - 2 * n) * B ** (2 * n)
            u = 0 * A
            for j in range(1, e + 1):
                if j > 1:
                    g *= h0
                z = nmod_poly([int(g[a]) for a in range(d, len(g), p)], N)
                u += (-1) ** (j - 1) * c(e, j) * z * h ** (e - j)
            u *= A ** (2 * i) * reduce_ring(D ** (2 * (e - 1)), B ** (2 * i))
            Z.append(u)
        values = []
        for i in range(e):
            values.append(Z[0])
            if i:
                assert not conv(Z[0], p**i)
            Z = [y - x for x, y in zip(Z, Z[1:])]
        return D, r * e + 2 * (e - 1), values

    def read(self, state, n):
        D, k, U = state
        a = (self.Q * self.P.inverse_series_trunc(n)).truncate(n)
        R = (a * a).truncate(n)
        g = (D**k).inverse_series_trunc(n)
        ans = []
        for i in range(n):
            ans.append(
                sum(self.comb(i, j) * int((g * v)[i]) for j, v in enumerate(U)) % self.N
            )
            g = (g * R).truncate(n)
        return ans


def states(B, data):
    tab = {}
    for e in [2, 3, 4, 5]:
        # Table 5 stores the two first variations at precision 2.
        f = LiftedDigits(B, e if e != 5 else 2)
        tab[e] = []
        for x, y in data:
            entry = f.init(y if e == 5 else x)
            layer = f.step(f.step(entry, 0), 0)
            tab[e].append(layer)
            print("layer", e, layer[0].degree(), layer[1], f.read(layer, 5))
    return tab
