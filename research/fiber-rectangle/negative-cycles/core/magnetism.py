"""A static observable evaluated in the trial spin states.

Independently of numerical energy differentiation, apply the hypercube
adjacency to the computed even vector. See centre.pdf for isolation in
the even sector and the error in this expectation value.
"""

from fractions import Fraction as Q
from centre import graph, parity
from spectrum import quotient, solve, TOL, decimal
from detune import cells, trial

if not __debug__:
    raise RuntimeError("Run without -O")


def main():
    for h, weak, coefficient, square in (
        (3, False, -Q(16, 1155), 1),
        (4, False, Q(41, 6400), 6),
        (4, True, Q(1, 1260), 1),
    ):
        degree = 2 if h == 4 and not weak else 1
        bundles = [cells(sgn) if weak else quotient(graph(parity(h, 9, sgn)), h) for sgn in (1, -1)]

        def value(bundle, m):
            if weak:
                z, val = trial(bundle, m, Q(m, 2), 1, observable=True)
                assert z < -Q(7, m)
            else:
                z, val = solve(bundle, h, m, 1, observable=True)
                if h == 4:
                    assert z < -Q(9, 4)
                else:
                    assert z < -Q(3, m)
            return val

        print("h", h, "eta", "1/2" if weak else "1", "magnetization order", degree)
        prev = None
        for m in (16384, 262144, 4194304):
            r = (value(bundles[0], m) - value(bundles[1], m)) * m**degree / coefficient
            error = Q(512 * m ** (degree + 1), TOL) / abs(coefficient)
            assert r > error
            lo, hi = r - error, r + error
            if square != 1:
                lo, hi = square * lo**2, square * hi**2
            assert decimal(lo) == decimal(hi)
            print("m", m, ("ratio squared" if square != 1 else "ratio"), decimal(lo))
            dev = max(abs(1 - lo), abs(1 - hi))
            assert prev is None or dev < prev
            prev = dev
        assert prev < Q(1, 100000)
    print("direct transverse magnetizations verified")


if __name__ == "__main__":
    main()
