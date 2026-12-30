"""All positive 11-adic layers. Standard library, Python 3.10+.
Run python3 -B all11.py from finite/eleventh, with assertions enabled.
"""
import sys
from pathlib import Path

base = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(base / "seventh"), str(base / "sixth")]
import eleven
from eleven import Poly, p
from lift import ordinary, convolution

# Row i, digit j is the coefficient of X^i z^j. A represents ten.
TABLES = {
    0: ("0600000000000 0553252188900 2011079718310 3866545107129 "
        "5280566A675AA 481A019A09667 6244908901258 3500000000051"),
    -1: ("0400000000003 7181A11751750 36A043262326A 02203403522A4 "
         "AA2A966945663 62966447194A8 6973036010A79 17423082597A9 "
         "0000000000001"),
}


def fixed(K, t):
    # H = K + K R_t(D+t)H. Arrays omit the constant term.
    h = K[:]
    w = [0] * len(h)

    def solve(left, right):
        if right == left + 1:
            i = left + 1 + t
            w[left] = -2 * i * (i + t + 1) * h[left] % p
            return
        mid = (right + left) // 2
        solve(left, mid)
        c = convolution(w[left:mid], K[:right-left-1], p)
        for j in range(mid, right):
            h[j] = (h[j] + c[j-left-1]) % p
        solve(mid, right)

    solve(0, len(h))
    return [0] + h[p-1::p]


def degree(a):
    return tuple(map(max, zip(*a.t)))


def check_polynomial(t, K, degree_bound):
    z = fixed(K, t)
    assert len(z) == degree_bound + 1
    P = Poly({(i, j): int(c, 11) for i, row in enumerate(TABLES[t].split())
              for j, c in enumerate(row)})
    d, e = degree(P)
    assert d <= 8 and e <= 12 and (0, 0) not in P.t and P.t[0, 1] != 0
    values = [0] * len(z)
    power = [1] + [0] * degree_bound
    for j in range(e + 1):
        for i in range(d + 1):
            a = P.t.get((i, j), 0)
            if a:
                for k in range(i, len(z)):
                    values[k] += a * power[k-i]
        if j < e:
            power = convolution(power, z, p)[:len(z)]
    assert not any(v % p for v in values)
    print("t", t, "bidegree", (d, e), "residual zero through", degree_bound)
    return P, z


def diagonal(A, D):
    # Extract positive diagonal coefficients 1, 2 of A/D.
    c = {}
    for i in range(3):
        for j in range(3):
            a = A.t.get((i, j), 0)
            for (k, l), b in D.t.items():
                if k + l and k <= i and l <= j:
                    a -= b * c[i-k, j-l]
            c[i, j] = a * pow(D.t[0, 0], -1, p) % p
    return (c[1, 1], c[2, 2])


def orbit(P, z, t):
    D = Poly({(i, i+j-1): a for (i, j), a in P.t.items()})
    A = Poly({(i, i+j): j*a for (i, j), a in P.t.items()})
    E = D
    for _ in range(p-2):
        E = E * D
    period = 10 if t == 0 else 20
    digits = []
    for a in range(1, period + 3):
        v = diagonal(A, D)
        print("a", a, "vector", v, "state size", len(A.t))
        if 2 * p**(a-1) < len(z):
            assert v == (z[p**(a-1)], z[2*p**(a-1)])
        digits.append(v)
        if a == 2:
            second = A
        if a == period + 2:
            assert A.t == second.t
        else:
            A = (A * E).cartier()
    print("state at a=2 repeats after", period, "steps")
    first_zero = []
    for s, (u, v) in enumerate(zip(digits, digits[1:]), 1):
        assert u != v
        if u[0] == v[0]:
            first_zero.append((s, (v[1] - u[1]) % p))
    print("first component equal, (s, second difference)", first_zero)
    assert first_zero == ([(5, 1), (10, 10)] if t == 0 else [(16, 8)])


def main():
    assert p == 11
    eleven.check()
    data = eleven.load()
    assert degree(data["P"]) == (5, 12)
    for key in ["Q"] + ["R" + str(i) for i in range(p)]:
        d, e = degree(data[key])
        assert d <= 4 and e <= 11
    degree_bound = 12 * (8 + 12 * 11 * 15) + 5 * 12 * 11 * 33
    print("resultant degree bound", degree_bound, "K through", p*degree_bound)
    _, K = ordinary(p*degree_bound, p)
    for t in (0, -1):
        P, z = check_polynomial(t, K, degree_bound)
        orbit(P, z, t)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    main()
