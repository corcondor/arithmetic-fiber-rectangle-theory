"""The two norm lattices, their markings and a conductor-six comparison."""
from math import isqrt
from fractions import Fraction as R
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "branches"))
from cm_pairs import CM  # noqa: E402


def vectors(n, u, w):
    # u Q = (u a+b)^2 + 41 b^2. Choose one of +/-.
    assert u*w-1 == 41
    for b in range(isqrt(u*n//41)+1):
        s = u*n-41*b*b
        for x in sorted({isqrt(s), -isqrt(s)}):
            if x*x == s and (x-b) % u == 0:
                a = (x-b)//u
                if b or a > 0:
                    assert u*a*a+2*a*b+w*b*b == n
                    yield a, b


def marks():
    print("j | -D | n | (a,b) up to sign")
    listed = {}
    for j, u, w, scalar in [(0, 3, 14, 0), (3, 3, 14, 1),
                             (28, 7, 6, 0), (32, 7, 6, 1)]:
        for d in CM:
            n = d if d % 4 else d//4
            for a, b in vectors(n, u, w):
                half = a % 2 and b % 2 == scalar
                if (d % 4 and not half) or (not d % 4 and half):
                    continue
                if d in (16, 27) and a % (2 if d == 16 else 3) == 0 and b % (2 if d == 16 else 3) == 0:
                    # The pure element of the larger order is present.
                    continue
                assert d not in listed
                listed[d] = j
                print(j, "|", d, "|", n, "|", (a, b))
    assert listed == {d: value % 41 for d, value in CM.items()
                      if value % 41 in (0, 3, 28, 32)}
    assert list(vectors(3, 7, 6)) == []
    assert list(vectors(27, 7, 6)) == [(-1, 2)]
    assert all(not list(vectors(n, 7, 6)) for n in range(1, 6))


def prod(z, t):
    # alpha beta = -6+pi. Result in the basis 1, pi.
    a, b = z
    c, d = t
    return -11*a*c-6*(a*d+b*c)-7*b*d, a*d-b*c


def left(x, y, z):
    a, b = z
    return (x-6*y)*a-7*y*b, 11*y*a+(x+6*y)*b


def sums(u, v):
    return tuple(a+b for a, b in zip(u, v))


def scale(z, s):
    return tuple(a*s for a in z)


def plane():
    A, B, G, U = (1, 0), (0, 1), (3, -4), (2, -1)
    X = scale(U, R(1, 3))
    assert prod(A, B) == (-6, 1)
    assert prod(G, G) == (-67, 0) and prod(X, X) == (-3, 0)
    assert sums(G, scale(X, 6)) == left(0, -1, B)
    assert sums(G, scale(X, 6)) != (0, 0)
    assert [left(x, R(y, 9), X) for x, y in
            [(R(16, 9), 1), (R(5, 9), 2), (R(28, 9), -5)]] == [A, B, G]
    def diff(z):
        s = z[0]*16+z[1]*5
        return s.numerator*pow(s.denominator, -1, 41) % 41
    ds = [diff(z) for z in (A, B, U, G, X)]
    assert ds == [16, 5, 27, 28, 9]
    for z in (A, B, U, G, X):
        assert diff(left(0, 1, z)) == 0
    assert diff(G)*3 % 41 == 2
    print("d(alpha, beta, delta, gamma, xi)/Omega mod 41:", *ds)


def generators():
    # Principal ideals selected by the indicated congruence.
    for q, u in [(3, 1), (11, 6)]:
        for k in (4, 8):
            n = q**k
            sol = []
            for y in range(isqrt(n//41)+1):
                a = isqrt(n-41*y*y)
                if a*a+41*y*y != n:
                    continue
                for b in {y, -y}:
                    if (a-u*b) % q == 0 and (a+u*b) % q:
                        sol.append((a, b))
            want = {3: (40, -11), 11: (14600, 171)}
            assert sol == ([] if k == 4 else [want[q]])
            print("generator of the power", q, k, ":", sol)
    assert 37**2+41*8**2 == 11**3*3 and 37 % 11 == 48 % 11


def cm():
    j = CM[27]
    co = [j**3-162000*j**2+8748000000*j-157464000000000,
          1488*j*j+40773375*j+8748000000, -j*j+1488*j-162000, 1]
    assert co == [-1879994705688000000000, 224179462188000000, -151013228706000, 1]
    def H(t):
        return sum(c*t**i for i, c in enumerate(co))
    assert all((H(t)-(t-32)*(t-28)**2) % 41 == 0 for t in range(41))
    lifts = [t for t in range(32, 41**2, 41) if H(t) % 41**2 == 0]
    print("H_-108 (constant first):", *co)
    print("simple root mod 41^2:", lifts)
    assert len(lifts) == 1
    print("comparison with -11,-28,-67 mod 41^2:",
          [CM[d] % 41**2 for d in (11, 28, 67)])


if __name__ == "__main__":
    marks()
    plane()
    generators()
    cm()
