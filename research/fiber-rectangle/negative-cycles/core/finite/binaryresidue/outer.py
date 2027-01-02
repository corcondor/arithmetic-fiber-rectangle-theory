"""Symbolic outer-ring calculation and a check using the original inverse.

Ring (Z/16Z)[rho,Y,Y^-1,c,c^-1]/(rho^4 - 2).
There is no truncation in Y or c in the symbolic part.
"""
from collections import defaultdict
from series import inverse


def norm(d, modulus=16):
    u = defaultdict(int)
    for (r, n, j), a in d.items():
        u[r % 4, n, j] += a << (r//4)
    return {k: a % modulus for k, a in u.items() if a % modulus}


def add(*terms):
    d = defaultdict(int)
    for scale, p in terms:
        for k, a in p.items():
            d[k] += scale*a
    return norm(d)


def mul(p, *rest):
    for q in rest:
        w = defaultdict(int)
        for (r, n, i), a in p.items():
            for (s, m, j), b in q.items():
                w[r+s, n+m, i+j] += a*b
        p = norm(w)
    return p


one = {(0, 0, 0): 1}
x = {(1, 1, 0): 1}    # rho Y
K = {(3, -1, 0): 1}   # rho^3/Y
c = {(0, 0, 1): 1}
d = {(0, 0, -1): 1}


def invert(p):
    u = one
    for _ in range(4):
        u = mul(u, add((2, one), (-1, mul(p, u))))
    assert mul(u, p) == one
    return u


def derivative(p, gamma):
    # gamma = delta log c
    w = {k: k[1]*a for k, a in p.items()}
    w1 = {k: k[2]*a for k, a in p.items()}
    return add((1, w), (1, mul(gamma, w1)))


def symbolic():
    b, gamma = one, {}
    for _ in range(17):
        prev = b, gamma
        db = derivative(b, gamma)
        b = add((1, one), (1, mul(x, b, add((1, b), (3, db)))),
                (-1, mul(K, c)), (-4, db))
        P = add((3, b), (-2, K))
        gamma = mul(add((2, b), (-1, K)), invert(P))
    assert (b, gamma) == prev
    r = add((-1, mul(gamma, d)))
    table = {
        (0, 0, -1): -4, (0, 4, -1): -4, (0, 0, 0): -4, (0, 4, 0): 8,
        (0, 8, -1): 8, (0, -4, 2): 8,
        (1, 1, 0): 4, (1, -3, 1): -4, (1, -3, 2): 8,
        (2, 2, -1): -2, (2, -2, -1): 4, (2, -2, 0): 2, (2, -2, 1): 4,
        (2, 2, 0): 8, (2, 10, -1): 8, (2, 2, 1): 8, (2, -2, 2): 8,
        (3, -1, -1): -1, (3, -1, 0): 2, (3, -1, 1): -4, (3, 3, 0): -4,
        (3, 3, -1): 8, (3, 3, 1): 8, (3, 7, 0): 8, (3, -5, 3): 8
    }
    assert r == norm(table)
    print("delta(d) mod 16 matched:", len(r), "monomials")
    g = one
    for _ in range(17):
        prev = g
        j = add((1, mul(add((1, P), (1, K)), g)), (-1, mul(P, derivative(g, gamma))))
        g = add((1, one), (-2, j), (1, mul(x, P, derivative(j, gamma))))
    assert g == prev
    L = norm(mul(g, add((1, b), (2, derivative(b, gamma)))), 4)
    assert L == norm({
        (0, 0, 0): 1, (0, 4, 0): 2, (1, 1, 0): -1, (1, 5, 0): 2,
        (2, 2, 0): 2, (2, 2, 1): 2, (2, 6, 0): 2,
        (3, -1, 1): 1, (3, -1, 0): 2
    }, 4)
    print("fixed factor mod 4 matched:", len(L), "monomials")
    return L


def check_by_inverse(L, nmax=80):
    # Direct residue substitution for t=u c^2, X=rho^3 u, Y=X c^2.
    # Here X powers may be cut off. We only work mod rho^8.
    # The only negative term in c is rho^3/X. Terms with three such
    # negative factors cost at least rho^9. Leave 12 spare powers.
    limit = nmax+12
    av = inverse(limit)[0]
    terms = {(3, -1, 0): 1}
    for n, coeff in enumerate(av):
        r = n % 4
        terms[r, n, 0] = -coeff >> ((3*n+r)//4)
    cx = norm(terms, 4)

    def prod(p, *more):
        for q in more:
            p = {k: h for k, h in norm(mul(p, q), 4).items() if k[1] <= limit}
        return p

    def inv(p):
        # Newton in X and rho together.
        z = one
        for _ in range(11):
            z = prod(z, add((2, one), (-1, prod(z, p))))
        assert all(j > nmax+3 or (r, j, i, a) == (0, 0, 0, 1)
                   for (r, j, i), a in prod(z, p).items())
        assert prod(z, p)[0, 0, 0] == 1
        return z

    dx = inv(cx)
    cxp = {k: k[1]*a for k, a in cx.items()}
    change = norm(add((1, one), (2, prod(cxp, dx))), 4)
    powers = {0: one}
    for j in range(1, 16):
        powers[j] = prod(powers[j-1], cx)
        powers[-j] = prod(powers[1-j], dx)
    def evaluate(p):
        # Y^j c^k = X^j c^(2j+k)
        res = {}
        for (r, j, k), h in p.items():
            res = add((1, res), (h, prod({(r, j, 0): 1}, powers[2*j+k])))
        return norm(res, 4)

    d2L = prod(dx, dx, evaluate(L))
    got0, got3 = {}, {}
    for n in range(nmax+1):
        if n % 4 == 0:
            y = prod(dx, change).get((0, n, 0), 0)
            if y:
                got0[n] = y
        if n % 4 == 3:
            y = prod(d2L, change).get((3, n, 0), 0)
            if y:
                got3[n] = y
        change = prod(change, dx, dx)
    assert got0 == {0: 1, 4: 3, 8: 2, 12: 2}, got0
    assert got3 == {3: 3, 7: 2}, got3
    print("direct inverse check through degree", nmax)
    print("d_0", got0, "nonnegative part of (d^2 L)_3", got3)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    check_by_inverse(symbolic())
