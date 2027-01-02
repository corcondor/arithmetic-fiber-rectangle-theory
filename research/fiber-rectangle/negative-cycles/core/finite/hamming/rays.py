"""Exact Laurent polynomial certificate for the ternary residue and its slope.

Run with Python 3.9+ and no external dependencies.
"""
from collections import defaultdict

MOD = 81


class Laurent(dict):
    """Map exponent i to coefficient of w**i in (Z/81)[w,1/w]."""

    def __init__(self, a):
        if isinstance(a, int):
            a = {0: a}
        super().__init__((i, c % MOD) for i, c in a.items() if c % MOD)

    def __add__(self, b):
        out = defaultdict(int, self)
        for i, c in Laurent(b).items():
            out[i] += c
        return Laurent(out)

    __radd__ = __add__

    def __mul__(self, b):
        out = defaultdict(int)
        for j, d in Laurent(b).items():
            for i, c in self.items():
                out[i + j] += c * d
        return Laurent(out)

    __rmul__ = __mul__

    def __sub__(self, b):
        return self + (-1) * b

    def __rsub__(self, b):
        return b + (-1) * self

    def __pow__(self, n):
        if n < 0:
            raise ValueError(n)
        return Laurent(1) if n == 0 else self * (self ** (n - 1))

    def derivative(self):
        return Laurent({i - 1: i * c for i, c in self.items()})


def check(a, b):
    if Laurent(a) != Laurent(b):
        raise ArithmeticError(f"identity failed: {a} != {b}")


z = Laurent({1: 1, 0: -1})
x = z * (1 + z ** 3)
dx = x.derivative()
invw3 = Laurent({-3: 1})
error = 1 - invw3 * dx
invdx = invw3 * sum(error ** j for j in range(4))
check(dx * invdx, 1)


def partial(a):
    return invdx * a.derivative()


def D(a):
    return x * partial(a)


def shift_squared(a):
    return a + 2 * D(a) + D(D(a))


# F = W/x, G = G_{-1}, Gp = (d/dm G_m)|_{m=-1}.
F = Laurent({-14: 54, -12: 27, -11: 27, -10: 54, -9: 63, -8: 54,
             -7: 27, -6: 9, -5: 15, -4: 33, -3: 45, -2: 66, -1: 13})
G = Laurent({-12: 27, -11: 54, -9: 54, -8: 54, -6: 45, -5: 9,
             -3: 57, -2: 57, -1: 54, 0: 6, 1: 79, 2: 36, 4: 36})
Gp = Laurent({-12: 54, -11: 27, -9: 54, -8: 27, -7: 27, -6: 27,
              -5: 27, -4: 72, -2: 42, -1: 3, 0: 59, 1: 11,
              2: 21, 3: 38, 4: 15, 5: 54, 6: 63, 7: 27})
W = x * F
V = W * partial(W)
K = x * F ** 3
U = K * G
Up = K * Gp
check(W, x + W * V - 2 * x * W * partial(V))
check(G, 1 - 2 * shift_squared(U))
A = U ** 2 - U
check(Gp, -2 * (shift_squared(Up) + 4 * A + 3 * D(A)))
beta = x * (F ** 2 * partial(V) - pow(2, -1, MOD) * (F * partial(W)) ** 2)
B = z * dx * beta * G
R = dx * F ** 3 * G
Rp = dx * F ** 3 * Gp
r = R.get(-1, 0)
rp = Rp.get(-1, 0)
negative_sum = sum(c for j, c in B.items() if j < 0) % MOD
alpha = (4 - 2 * r) % MOD
slope = (4 * r - 2 * rp) % MOD
check(sum(B.values()), 0)
check(r, 66)
check(rp, 48)
check(negative_sum, 9)
check(alpha, 34)
check(slope, 6)
if __name__ == "__main__":
    print("Verified Laurent identities modulo 81")
    print(f"residue R = {r}, derivative = {rp}, negative sum = {negative_sum}")
    print(f"alpha = {alpha}, derivative = {slope}")
