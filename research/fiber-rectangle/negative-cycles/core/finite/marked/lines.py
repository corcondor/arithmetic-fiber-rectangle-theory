"""The lift of a line and the projective local units at 2.

Coordinates are X+Y*rho with rho^2=-41, modulo odd rational scalars.
"""
from ray import mult, norm


def line(z, m):
    x, y = z
    assert (x+y) % 2
    if x % 2:
        return 1, (y*pow(x, -1, m)) % m
    return (x*pow(y, -1, m)) % m, 1


def check(a):
    m = 2**a
    W = [(1, y) for y in range(0, m, 2)]+[(x, 1) for x in range(0, m, 2)]

    def product(x, y):
        return line(mult(x, y), m)

    U = (1, 0)
    X = U
    powers = set()
    while X not in powers:
        powers.add(X)
        X = product(X, (1, 2))
    assert X == U
    assert powers == set(W[:m//2])
    assert {product(X, (0, 1)) for X in powers} == set(W[m//2:])
    sq = [product(X, X) for X in W]
    assert set(sq) == {(1, y) for y in range(0, m, 4)}
    counts = {t: 0 for t in set(sq)}
    for z in sq:
        counts[z] += 1
    assert set(counts.values()) == {min(m, 4)}
    for t in powers:
        image = lambda x: product(t, (x[0], -x[1]))
        if a >= 2:
            assert (-norm(t)) % 8 == (7 if t[1] % 4 == 0 else 3)
            assert counts.get(t, 0) == (4 if t[1] % 4 == 0 else 0)
        if a <= 8:
            assert all(image(image(x)) == x for x in W)
            assert sum(image(x) == x for x in W) == counts.get(t, 0)
            for x in W:
                q = image(x)
                assert line(q, 2) == line(x, 2)
                if a >= 2:
                    assert (line(q, 4) == line(x, 4)) == ((-norm(t)) % 8 == 7)
    # Along eight rational 3-isogenies the action is -40-11*rho.
    X, it = U, 0
    while True:
        X = product(X, (-40, -11))
        it += 1
        if X == U:
            break
        assert it <= m
    assert 8*it == 2**max(4, a)
    print(a, m, m//2, len(counts), 8*it, m//it)


if __name__ == "__main__":
    print("a lines images squares period orbits")
    for k in range(1, 14):
        check(k)
