"""The common repeated root of two exact recurrences in characteristic 41."""

from collections import Counter
from itertools import permutations
from math import isqrt, prod
from states import (apply, divide, divmodp, mul, pgcd, read)

P = 41


def poly_value(f, u, p):
    y = 0
    for t in reversed(f):
        y = (u*y + t) % p
    return y


def project(h, z, e=16, p=P):
    """Return a,b for E(S)z(n)=e^n(a+nb). S advances one step."""
    q = [p-e, 1]
    w = mul(q, q, p)
    v = divide(h, w, p)
    y = poly_value(v, e, p)
    d = poly_value([i*t % p for i, t in enumerate(v) if i], e, p)
    x = pow(y, -1, p)
    inv = [(x + e*d*x*x) % p, (-d*x*x) % p]
    g = mul(v, inv, p)
    assert divmodp(g, w, p)[1] == [1] and not divmodp(g, v, p)[1]
    assert divmodp(mul(g, g, p), h, p)[1] == g
    a = apply(z, g, p)
    b = apply(z, divmodp(mul(g, [p-1, pow(e, -1, p)], p), h, p)[1], p)
    print('  multiplicity two, degree', len(h)-1, 'values', y, d, 'inverse', inv)
    return a, b


def pairs():
    data = []
    for t in [0, 1]:
        g, m = read(f'test41t{t}', P)
        h = divide(g, [0, 40, 1], P)
        if t:
            h = divide(h, [1]*11, P)
        z = [[(v-u) % P for u, v in zip(x, y)] for x, y in zip(m[1:], m[2:])]
        data.append((h, *project(h, z)))
    (h, a, b), (l, c, d) = data
    r = pgcd(h, l, P)
    assert pgcd(r, [(i*x) % P for i, x in enumerate(r) if i], P) == [25, 1]
    rows = list(zip(a, b, c, d))
    assert rows[0] == (23, 21, 21, 19)
    assert rows[28] == (39, 18, 6, 28)
    assert len(rows) == 380
    for j in range(1, len(rows)//P+1):
        a0, b0, c0, d0 = rows[j-1]
        assert rows[j*P-1] == tuple((16*y) % P for y in (a0+b0, b0, c0+d0, d0))
    return rows


def dynamics(rows):
    ranks = Counter()
    ratios = Counter()
    for j, (a, b, c, d) in enumerate(rows, 1):
        assert (d+3*b) % P == 0, (j, a, b, c, d)
        ranks[2 if (a*d-b*c) % P else int(any((a, b, c, d)))] += 1
        ratios[(3*a+c)*pow(b, -1, P) % P if b else ('constant' if
                (3*a+c) % P else 'contained')] += 1
    print('rank counts', sorted(ranks.items()))
    print('ratios', [ratios[k] for k in range(P)],
          'constant', ratios['constant'], 'contained', ratios['contained'])
    print('fixed evolution', ratios[16], 'first degeneracy', rows[28])
    u, v = 23, 21
    visited = set()
    for n in range(205):
        assert (u, v) not in visited
        visited.add((u, v))
        assert (3*u+v) % P == 8*pow(16, n, P) % P
        assert (u-5*v-n*(3*u+v)) % P == 0
        u, v = (19*u+v) % P, (-9*u+13*v) % P
    assert (u, v) == (23, 21)
    print('least period', len(visited))


def determinant(a):
    return sum((-1)**sum(i > j for k, i in enumerate(s) for j in s[k+1:]) *
               prod(row[i] for row, i in zip(a, s)) for s in permutations(range(len(a))))


def resultant():
    # Multiplication by f on Z[x]/Phi_5 with the power basis.
    f, g = [864, -730, 729], [1]*5
    a = [f+[0]]
    for i in range(3):
        b = [0]+a[-1]
        a.append([x-b[-1] for x in b[:4]])
    big = 7267728431
    assert determinant(a) == P*big
    for q, z in [(P, 16), (big, 4699297134)]:
        assert all(q % j for j in range(2, isqrt(q)+1))
        assert pgcd([x % q for x in f], g, q) == [q-z, 1]
        e = pow(z-1, (q-1)//2, q)
        assert e == (q-1 if q == P else 1)
        print('prime', q, 'root', z, 'Euler witness', e)


if __name__ == '__main__':
    dynamics(pairs())
    resultant()
