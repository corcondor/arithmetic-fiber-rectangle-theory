"""Algebraic checks for Sections 28.4AP--BG. Python standard library.

The proof uses geometry beyond polynomial identities. Examples and arithmetic
in this script do not constitute a proof of any assertion on arbitrary families.
"""
from fractions import Fraction as Q
from itertools import permutations, product, combinations

if not __debug__:
    raise RuntimeError("Run without -O")


def e2(d):
    a, b, c = d
    return a*b+b*c+a*c


def test_directions():
    roots = ((1, 0), (0, -1), (-1, 1))
    a = (Q(2), Q(3), Q(-1, 6))
    q = [1+x*x for x in a]
    assert a[0]*a[1]*a[2] == -1
    observed = []
    for pi in permutations(range(3)):
        x, y, z = [[(roots[i][b]-a[i]**2*roots[j][b])/q[i] for b in range(2)]
                   for i, j in enumerate(pi)]
        det = (x[0]-z[0])*(y[1]-z[1])-(y[0]-z[0])*(x[1]-z[1])
        vals = [1/q[0], -1/q[1], Q(0)]
        assert sum(a*b for a, b in zip(vals, q)) == 0
        d = list(vals)
        for i, j in enumerate(pi):
            d[j] -= vals[i]*a[i]**2
        observed.append((det, e2(d)))
        print("Coordinate order", "".join(str(i+1) for i in pi), det, e2(d))
    assert observed == [(Q(u, v), Q(s, t)) for u, v, s, t in [
        (781, 925, -12, 25), (417, 370, -57, 100),
        (-441, 370, -99, 100), (-1886, 925, -81, 100),
        (-1886, 925, -91, 100), (264, 185, -16, 25)]]


def test_parametrization():
    # Clear denominators by D*r. Individual degrees of the polynomial
    # identities below are at most 12 in p and 6 in r. A larger grid
    # certifies them exactly.
    for p, r in product(range(1, 16), repeat=2):
        D = p*p+p+1
        W = D*r
        d = (p*(p+1)*W, (p+1)*W, -p*W)
        a = p*(p+1)*((p+1)*r*r+p)
        b = p*(p+1)*(-r*r-p-1)
        c = -a-b
        assert e2(d) == 0
        assert ((p+1)*a+p*b) == p*(p+1)*r*W
        assert (a+(p+1)*b) == -p*(p+1)*D
        x, y, z = (s+t for s, t in zip((a, b, c), d))
        X, Y, Z = (s-t for s, t in zip((a, b, c), d))
        assert x*y*z == X*Y*Z
        assert x == p*(p+1)*(p+r)*((p+1)*r+1)
        assert y == (p+1)*(p-r)*(p*r-p-1)
        assert z == -p*(p*r+p+1)*(p*r+r-1)
        assert X == -p*(p+1)*(p-r)*(p*r+r-1)
        assert Y == -(p+1)*(p+r)*(p*r+p+1)
        assert Z == -p*(p*r-p-1)*(p*r+r+1)
        assert x*y == (p+1)**2*p*(p-r)*(p+r)*(p*r-p-1)*((p+1)*r+1)
    print("Parametrization and all six factors: exact interpolation on 15 x 15 grid.")


def test_branch():
    # r=(a*p+b)/(c*p+d), graphs on P^1 x P^1.
    graphs = [(1, 0, 0, 1), (-1, 0, 0, 1), (1, 1, 1, 0), (0, -1, 1, 1)]
    meets = {}
    for i, j in combinations(range(4), 2):
        a, b, c, d = graphs[i]
        e, f, g, h = graphs[j]
        assert a*d-b*c and e*h-f*g
        coeff = (a*g-c*e, a*h+b*g-c*f-d*e, b*h-d*f)
        assert coeff[1]**2-4*coeff[0]*coeff[2] != 0
        if next(t for t in coeff if t) < 0:
            coeff = tuple(-t for t in coeff)
        meets.setdefault(coeff, []).append((i, j))
    assert set(meets) == {(0, 2, 0), (1, -1, -1), (1, 1, 1),
                          (1, 1, -1), (1, 3, 1)}
    # All four monic quadratics are irreducible over Q.
    assert {b*b-4*a*c for a, b, c in meets if a} == {-3, 5}
    assert sorted(meets[(1, 1, 1)]) == [(0, 3), (1, 2)]
    assert meets[(0, 2, 0)] == [(0, 1)]
    # Only the first two graphs meet each other over p=0, infinity.
    assert sum(len(v) for v in meets.values()) == 6
    print("Branch locus: two transverse triple points and",
          4+2*(6-1), "ordinary double points.")
    # Six vectors joining unequal i,j in two groups are zero divisors.
    # Independent square classes before quotient = 5, after quotient = 4.
    masks = []
    for subset in range(64):
        if subset.bit_count() % 2 == 0:
            masks.append(tuple(((subset >> i) ^ (subset >> (j+3))) & 1
                               for i in range(3) for j in range(3) if i != j))
    covering_degree = len(set(masks))
    branch_points = sum(bool(sum(col)) for col in zip(*masks))
    genus = 1+(-2*covering_degree + branch_points*covering_degree//2)//2
    assert (covering_degree, branch_points, genus) == (16, 6, 9)
    print("Projective cover: degree", covering_degree,
          "ramified values", branch_points, "genus", genus)


def test_cutoffs():
    lo, hi = Q(45180100180492, 10**14), Q(45180100180493, 10**14)
    assert 24*lo**4 < 1 < 24*hi**4
    assert 12*lo**3 > 1 and 5*lo**2 > 1
    assert max(Q(3, 2), 1+hi, Q(1, 4)+3*hi) < 4*lo
    assert 4*hi < 1+2*lo < Q(3, 2)+lo < 2
    print("Final exponent between", float(4*lo), "and", float(4*hi))


if __name__ == "__main__":
    test_directions()
    test_parametrization()
    test_branch()
    test_cutoffs()
    print("PASS")
