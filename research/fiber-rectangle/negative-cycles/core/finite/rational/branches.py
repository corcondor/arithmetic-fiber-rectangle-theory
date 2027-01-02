"""Exact characteristic-p Newton branches, logarithmic sections and jets.
Original questions by Yuta Shibahara (corcondor). Joint research with AI.
Python >=3.10, python-flint. Run with assertions enabled.
"""

from flint import nmod_poly, nmod_mat


def poles():
    # Coefficients at a nonzero pole u=alpha+z, Z=alpha^2.
    # rho = sum A_j(Z) z^(j-2) / alpha^(j+1).  Verify the recurrence.
    from fractions import Fraction as F

    A = [
        [-3],
        [F(9, 5)],
        [F(-63, 50), F(1, 2)],
        [F(261, 250), F(-1, 2)],
        [F(-2727, 2500), F(3, 5), F(-1, 20)],
        [F(66663, 37500), F(-40500, 37500), F(4625, 37500)],
        [0],
    ]
    for k in range(7):
        row = [F(0)] * 4
        for i, a in enumerate(A[k]):
            row[i] += (k - 2) * (k - 3) * a
        if k >= 2:
            for i, a in enumerate(A[k - 2]):
                row[i + 1] -= 2 * a
        for n in (k, k - 1):
            for m in range(n + 1):
                for i, a in enumerate(A[m]):
                    for j, b in enumerate(A[n - m]):
                        row[i + j] += 2 * a * b
        if k != 6:
            assert not any(row), (k, row)
        else:
            assert [3125 * r for r in row] == [-3 * 14553, 3 * 9375, -3 * 1250, 0]
    assert {abs(5 - 30 * e - 42 * n) for e in range(2) for n in range(3)} == {
        5,
        25,
        37,
        67,
        79,
        109,
    }
    assert (1250 * 198**2 - 9375 * 198 * 25 + 14553 * 25**2) % 67
    assert (9375 * 198 - 25 * 14553) % 109
    print("pole recurrence through index 6, exclusions 67 and 109: verified")


DATA = {
    5: ([1, -1], [1]),
    37: ([-11, -6], [26, 20, 1]),
    79: ([-57, -36, -18, 2], [22, 65, 16, 17, 1]),
}


def derivative(num, den):
    return num.derivative() * den - num * den.derivative(), den**2


def reduce_pair(a, b):
    g = a.gcd(b)
    a, b = a // g, b // g
    z = int(b[0])
    assert z
    s = pow(z, -1, b.modulus())
    return a * s, b * s


def section(a, b):
    p = a.modulus()
    z = a * b ** (p - 1)
    return reduce_pair(nmod_poly([int(z[i]) for i in range(0, len(z), p)], p), b)


class Branch:
    def __init__(self, p):
        self.p = p
        t = self.t = nmod_poly([0, 1], p)
        P, Q = (nmod_poly(row, p) for row in DATA[p])
        assert not P.gcd(Q).degree()
        self.P, self.Q, self.A = P, Q, P * Q
        assert P[0] == Q[0] and int(Q[0])
        T = self.T = t * (P.derivative() * Q - P * Q.derivative())
        U = self.U = P * Q + 2 * T
        num, den = derivative(U, Q**2)
        assert (P * Q - P * P - t * U) * den == t * t * num * Q**2
        print("Newton branch at", p, "verified")

    def equation(self, tau, rhs):
        # (x + y theta + z theta^2)f = w, theta=t d/dt.
        p, t, P, Q, A, U, T = self.p, self.t, self.P, self.Q, self.A, self.U, self.T
        w = t * U**3
        x = P**4 * Q**2 + 2 * tau * (2 * tau + 1) * w
        y = (
            2
            * t
            * A
            * (t * (U * A.derivative() - A * U.derivative()) + (3 * tau + 1) * U**2)
        )
        z = 2 * t * A**2 * U
        if rhs == "seed":
            w = -(U * T * P * Q + ((Q - P) ** 2 // t) * P**2 * Q**2 * pow(2, -1, p))
            if tau == -1:
                w *= t * P**2
                x, y, z = x * Q**2, y * Q**2, z * Q**2
        else:
            assert rhs == "kernel"
        return x, y, z, w

    def solve(self, tau, rhs):
        p, t = self.p, self.t
        x, y, z, w = self.equation(tau, rhs)
        co = [
            (int(x[j]), int(y[j]), int(z[j]))
            for j in range(1, max(map(len, (x, y, z))))
        ]
        assert not int(y[0]) and not int(z[0])
        a0 = pow(int(x[0]), -1, p)
        n = 1280
        f = []
        for j in range(n):
            s = int(w[j])
            for k, (c, d, e) in enumerate(co[:j], 1):
                i = j - k
                s -= (c + i * (d + i * e)) * f[i]
            f.append(s * a0 % p)
        # Rational reconstruction suggests a numerator and denominator.
        # The exact polynomial identity below proves the answer.
        G, R, H, S = nmod_poly(f, p), t**n, t**0, 0 * t
        while G.degree() >= n // 2:
            q, r = divmod(R, G)
            S, H, R, G = H, S - q * H, G, r
        G, H = reduce_pair(G, H)
        a, b = derivative(G, H)
        c, d = derivative(t * a, b)
        assert x * G * b * d + y * t * a * H * d + z * t * c * H * b == w * H * b * d
        # Return the pullback of f(x) dx/x in units of dt/t.
        return reduce_pair(G * self.U, H * self.A)

    def extract(self, pair, n):
        # Residues of x(t)^(-j) f(x(t)) dx/x.
        g, h = pair
        r = (g * h.inverse_series_trunc(n)).truncate(n)
        a = (self.Q * self.P.inverse_series_trunc(n)).truncate(n)
        s = (a * a).truncate(n)
        out = []
        for j in range(n):
            out.append(int(r[j]))
            r = (r * s).truncate(n)
        return out

    def cycle(self, tau, rhs):
        states = [self.solve(tau, rhs)]
        while True:
            v = section(*states[-1])
            if v in states:
                start, d = states.index(v), len(states) - states.index(v)
                break
            states.append(v)
            assert len(states) < 18
        head = [self.extract(pair, 2)[1] for pair in states]
        print(
            " ", tau, rhs, "preperiod", start, "period", d, "first coefficients", head
        )
        if self.p == 79:
            if rhs == "kernel":
                assert all(x != y for x, y in zip(head, head[1:] + [head[start]]))
                assert head == (
                    [1, 27, 26, 29] if tau == 0 else [1, 77, 56, 65, 15, 39, 3]
                )
                assert (start, d) == ((2, 2) if tau == 0 else (1, 6))
            if tau == -1:
                assert (start, d) == (1, 6)
        elif rhs == "kernel":
            assert d == 1
        return states, start, d


def rec(g, n):
    p = g.modulus()
    t = nmod_poly([0, 1], p)
    r, h, s = t**n, t**0, t * 0
    while g.degree() >= n // 2:
        q, v = divmod(r, g)
        s, h, r, g = h, s - q * h, g, v
    return reduce_pair(g, h)


def determinant(row, t, p):
    m = max(max(q.degree() for q in row), 0)
    assert m < p
    values = nmod_poly([], p)
    for a in range(m + 1):
        A = []
        for j in range(p):
            col = [0] * p
            for i in range(m + 1):
                col[(j + i) % p] = int(row[j][i]) * (a if j + i >= p else 1) % p
            A.append(col)
        v = int(nmod_mat(A, p).det())
        pol = t**0
        for b in range(m + 1):
            if a != b:
                pol = pol * (t - b) * pow(a - b, -1, p)
        values += v * pol
    return values


def verify():
    assert __debug__
    poles()
    for p in DATA:
        B = Branch(p)
        P, Q, t = B.P, B.Q, B.t
        det = determinant(
            [2 * P - Q + t * Q * ((j + 1) * (2 * j + 1)) for j in range(p)], t, p
        )
        expected = {
            5: 1 - t,
            37: 6 * (t + 10) * (t + 14),
            79: 75 * (t**2 + 28 * t + 49) * (t**2 + 48 * t + 41),
        }[p]
        assert det == expected
        print("linear determinant", list(map(int, det.coeffs())))
        assert all(
            f.degree() <= (2 if p == 79 else 1) for f, e in (det * P * Q).factor()[1]
        )
        for tau in (0, -1):
            for rhs in ("kernel", "seed"):
                B.cycle(tau, rhs)


if __name__ == "__main__":
    verify()
