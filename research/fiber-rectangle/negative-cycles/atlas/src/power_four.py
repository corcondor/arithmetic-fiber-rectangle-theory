"""Finite checks for Sections 28.4AA--AO of the NCV notes.

Only the identities, small local determinants, and exponent comparisons are
tested here. The dimension, degree, and uniformity statements use proofs.
Python 3.10+ standard library, with assertions enabled.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod

if not __debug__:
    raise RuntimeError("Run without -O")


def e2(d):
    x, y, z = d
    return x*y+x*z+y*z


def norm(d):
    return sum(d)**2-3*e2(d)


def leading():
    # Polynomials of individual degree <= 3. Four distinct values in each
    # variable suffice, by repeated univariate polynomial interpolation.
    grid = (-2, -1, 0, 2)
    for s1, s2, a, b, c in product(grid, repeat=5):
        s, d = (s1, s2, -s1-s2), (a, b, c)
        p = prod(x+y for x, y in zip(s, d))
        q = prod(x-y for x, y in zip(s, d))
        assert p-q == 2*(-b*s1*s1-a*s2*s2+(c-a-b)*s1*s2+a*b*c)
        assert (c-a-b)**2-4*a*b == sum(d)**2-4*e2(d)
    for d in product(grid, repeat=3):
        for h in grid:
            W = e2([x-h for x in d])
            assert (sum(d)-3*h)**2 == norm(d)+3*W
            u, v = d[0]-d[2], d[1]-d[2]
            assert norm(d) == u*u-u*v+v*v
    # On v^2+r^2+s^2=0 the fourth degree part has four distinct roots
    # in the ratio r/s, none above a zero coordinate.
    for x, y in product(grid, repeat=2):
        assert norm((-x, -y, -x-y)) == x*x-x*y+y*y
    assert (-1)**2-4 == -3 and all(t*t-t+1 != 0 for t in (-1, 0))
    print("Quadratic, cubic and discriminant identities: exact interpolation passed.")


def six_points():
    edges = []
    for i, j in product(range(3), repeat=2):
        if i != j:
            edges.append((i, j+3))
    good = []
    for subset in range(64):
        if all(((subset >> i) + (subset >> j)) % 2 == 0 for i, j in edges):
            good.append(subset)
    assert good == [0, 63]
    checked = 0
    for a, b in combinations(range(1, 15), 2):
        d = (Q(a), Q(b), -Q(a*b, a+b))
        assert e2(d) == 0 and sum(d)
        seen = set()
        for i, jj in edges:
            j = jj-3
            k = 3-i-j
            s = [0, 0, 0]
            s[i], s[j], s[k] = -d[i], d[j], d[i]-d[j]
            x = [(u+v)/2 for u, v in zip(s, d)]
            y = [(u-v)/2 for u, v in zip(s, d)]
            assert prod(x) == prod(y) == 0 and sum(s) == 0
            assert [z for z, h in enumerate(x+y) if h == 0] == [i, jj]
            seen.add(tuple(s))
        assert len(seen) == 6
        checked += 1
    print("Six zeroes, checked directions:", checked, "even subsets:", good)


def conics():
    # Pairs (a,b) represent a+b*rho. rho^2-rho+1=0.
    def sign(x, s):
        return tuple(s*q for q in x)

    def conj(x):
        a, b = x
        return a+b, -b

    one, rho, last = (1, 0), (0, 1), (-1, 1)
    c = [one, sign(rho, -1), last]
    for p, q in product(range(3), repeat=2):
        w = [v for i, v in enumerate(c) if i != p]
        w += [sign(v, -1) for i, v in enumerate(c) if i != q]
        assert len(set(w)) == 4
        # The two factors are independent even modulo the sum of squares.
        # Check the rank of the matrix with rows (1,a,b).
        assert any((y[0]-x[0])*(z[1]-x[1]) != (z[0]-x[0])*(y[1]-x[1])
                   for x, y, z in combinations(w, 3))
        for vals in product(range(3), repeat=4):
            r = iter(vals)
            d = [0 if i == p else next(r) for i in range(3)]
            d = [v-(0 if i == q else next(r)) for i, v in enumerate(d)]
            A, B = (sum(x[i]*v for x, v in zip(w, vals)) for i in range(2))
            u, v = conj((A, B))
            assert A*v+B*u+B*v == 0 and A*u-B*v == norm(d)
    print("All nine zero-coordinate choices: distinct coefficients, rank and norm passed.")


def det(a):
    a = [list(row) for row in a]
    sign = scale = 1
    for j in range(len(a)-1):
        pivot = next((i for i in range(j, len(a)) if a[i][j]), None)
        if pivot is None:
            return 0
        if pivot != j:
            sign = -sign
            a[pivot], a[j] = a[j], a[pivot]
        for i in range(j+1, len(a)):
            for k in range(j+1, len(a)):
                num = a[i][k]*a[j][j]-a[i][j]*a[j][k]
                a[i][k], rem = divmod(num, scale)
                assert rem == 0
        scale = a[j][j]
    return sign*a[-1][-1]


def local():
    # The models are a high-codimension monomial curve, the quadratic
    # Veronese cone, and a smooth affine plane in four-space. The
    # semigroup of the curve contains 4,5,6,7 and has multiplicity 4.
    tests = 0
    for p in (2, 3, 5, 7):
        cloud = [(p*i, p*j) for j in range(8) for i in range(8-j)]
        for m, mu in ((1, 4), (2, 2), (2, 1)):
            for size in (10, 15, 21, 28):
                if m == 1:
                    matrix = [[(p*i)**k for k in [0, *range(4, size+3)]]
                              for i in range(1, size+1)]
                else:
                    # Monomials of degree exactly 0, mu, 2*mu, ...
                    ex = [(i, mu*k-i) for k in range(9) for i in range(mu*k+1)]
                    # Select independent evaluation rows over the rationals.
                    matrix = []
                    pivots = {}
                    for x, y in cloud+[(p*i, p*j) for i, j in product(range(12), repeat=2)]:
                        row = [x**a*y**b for a, b in ex[:size]]
                        r = list(map(Q, row))
                        for i in range(size):
                            z = r[i]
                            if not z:
                                continue
                            if i not in pivots:
                                pivots[i] = [v/z for v in r]
                                matrix.append(row)
                                break
                            r = [v-z*w for v, w in zip(r, pivots[i])]
                        if len(matrix) == size:
                            break
                assert len(matrix) == size
                z = abs(det(matrix))
                assert z
                assert all(z % p**max(0, j*size-mu*j**(m+1)) == 0
                           for j in range(1, size+1))
                tests += 1
    print("Nonzero integer interpolation determinants (finite examples):", tests)


def exponents():
    lo, hi = Q(4518010018, 10**10), Q(4518010019, 10**10)
    assert 24*lo**4 < 1 < 24*hi**4
    assert hi < Q(1, 2)
    assert max(1+2*hi, Q(1, 4)+3*hi, 4*hi) < Q(3, 2)+lo
    assert max(1+Q(1, 2), Q(1, 4)+1, Q(3, 2)) == Q(3, 2)
    print("Bound for the exponent (strict):", float(lo+Q(3, 2)), float(hi+Q(3, 2)))


if __name__ == "__main__":
    leading()
    six_points()
    conics()
    local()
    exponents()
    print("PASS")
