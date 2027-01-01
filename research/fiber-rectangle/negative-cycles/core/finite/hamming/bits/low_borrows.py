"""Finite coefficient checks for the odd-index borrow criterion.

Laurent lifting follows the method in hamming/residue.py.  Only small
residue rings occur.  There is no loop over depths m.
"""
from collections import defaultdict
if not __debug__: raise SystemExit("Enable assertions")


def v(a):
    return (a & -a).bit_length() - 1 if a else float('inf')


mod = 128


class Poly(dict):
    """Laurent polynomial in y.  For A(z), substitute z for the variable."""
    def __init__(self, data):
        if isinstance(data, int):
            data = {0: data}
        super().__init__({j: a % mod for j, a in data.items() if a % mod})

    def __add__(self, b):
        c = defaultdict(int, self)
        for j, a in Poly(b).items():
            c[j] += a
        return Poly(c)

    __radd__ = __add__

    def __mul__(self, b):
        c = defaultdict(int)
        for j, a in self.items():
            for i, d in Poly(b).items():
                c[i + j] += a * d
        return Poly(c)

    __rmul__ = __mul__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return b + (-self)

    def dz(self):
        return Poly({j - 1: -j * a for j, a in self.items()})

    def div(self, n):
        assert all(a % n == 0 for a in self.values())
        return Poly({j: a // n for j, a in self.items()})

    def reduce(self, n):
        return Poly({j: a % n for j, a in self.items()})

    def divide_by_z(self):
        assert min(self, default=0) >= 0
        accum, c = 0, {}
        for j in range(max(self, default=-1) + 1):
            accum += self.get(j, 0)
            c[j] = accum
        assert accum % mod == 0
        return Poly(c)


y = Poly({1: 1})
z = 1 - y
d = Poly(1)
for _ in range(6):
    d = 1 + 2 * z * d
assert d * (1 - 2 * z) == Poly(1)


def dx(P):
    return d * P.dz()


def euler(P):
    return y * z * dx(P)


def lift(w):
    W = z * w
    V = W * dx(W)
    return y + w * V - 2 * y * W * dx(V)


w = Poly(1)
for _ in range(14):
    w = lift(w)
assert w == lift(w)
g = w * w * w
K = z * g * Poly({-2: 1})

# C/z, then A in y and alpha in z.
F = w
for _ in range(3):
    F = w * dx(z * F)


def step(C):
    return F - 2 * dx(z * z * z * g * dx(z * C)).divide_by_z()


C = F
for _ in range(7):
    C = step(C)
assert C == step(C)
A = (1 - 2 * z) * C
alpha = Poly(0)
for i in range(max(A), -1, -1):
    alpha = alpha * z + A.get(i, 0)
assert alpha == Poly({0: 1, 1: -24, 3: 92, 4: 112, 5: 104, 6: 64,
                      7: 16, 8: 64, 9: 64, 11: 64})


def moving(m):
    f = 2 * m * m * (m + 1)

    def advance(G):
        U = K * G
        V = euler(U) + f * U * U
        return 1 - 2 * ((3 * m * m + 2 * m) * U - (3 * m + 1) * V
                        + euler(V) + f * U * V)

    G = Poly(1)
    for _ in range(7):
        G = advance(G)
    assert G == advance(G)
    H = -(g * G * (1 - 2 * z)) * Poly({-2: 1})
    assert H.get(0, 0) % 32 == 20
    two_I = Poly(0)
    for j, a in H.reduce(64).items():
        if not j:
            continue
        b = j & -j
        assert abs(j) < 32 and 2 * a % b == 0
        two_I += (Poly({j: 1}) - 1) * (2 * a // b * pow(j // b, -1, 8))
    c = 7 if m % 4 == 1 else 3
    assert two_I.reduce(8) == Poly({-8: 2, -6: 4, -4: 1, -2: c,
                                    0: (-7 - c) % 8})
    return K * G, two_I.reduce(8)


U_I = {m: moving(m) for m in range(1, 64, 2)}


def dynamic(q, r):
    # For q>=4 use q=4 as N=0 mod 8 and N/2=0 mod 8.
    N = 1 << q
    m = N * r - 1
    U, two_I = U_I[m % 64]
    D = m * m * r * two_I
    if q >= 2:
        exp = 1 + N * D + N * N // 2 * D * D
    else:
        J = Poly({-2: 1}) - 1
        # 8/3 = 8 mod 16.
        B = 2 * D - 2 * J + 2 * J * J - 8 * J * J * J + 4 * J * J * J * J
        assert not B.reduce(4)
        exp = (1 + 2 * J) * (1 + B + B.div(2) * B)
    E = A * ((1 - 2 * m * N * r * U) * exp - 1)
    return E.div(N).reduce(8)


def low(T, K, q):
    return sum(T % (1 << j) < K % (1 << j) for j in range(1, q + 5))


if __name__ == '__main__':
    for q in range(1, 5):
        N = 1 << q
        for r in (1, 3, 5, 7):
            T = (2 * r - 8) * N - 3
            e = q - 2 + r.bit_count() + (r >= 5)
            E = dynamic(q, r)
            for parity in (0, 1):
                k = (r + 8 * parity) * N - 2
                assert low(T, k, q) == e
                assert (T % (16 * N) < k % (16 * N)) == (r >= 5)
                for j, a in alpha.items():
                    if j:
                        assert v(a) + low(T - j, k - j, q) > e
                for j, a in E.items():
                    assert q + v(a) + low(T - j, k, q) > e
            if q == 4:
                assert set(E) <= {-8, -6, -4, -2, -1, 0, 1}
            print(f'q={q}, r={r}, low={e}, E/N mod 8={dict(sorted(E.items()))}')
    print('All low-borrow certificates passed.')
