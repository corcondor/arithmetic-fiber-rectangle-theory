"""Regression tests for the joint-degree proof in Positive moments."""
from functools import cache
from math import factorial, comb, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "momenttransfer"))
from polar import symbol


@cache
def gaps(a):
    if len(a) == 1:
        return a[0]**4
    return ((a[-1]**2-sum(a)**2)*gaps(a[:-1])
            +(sum(a)**2-a[0]**2)*gaps(a[1:])
            +sum((x*x-y*y)*gaps(a[:i]+(x+y,)+a[i+2:])
                 for i, (x, y) in enumerate(zip(a, a[1:]))))


def check(m, rest):
    d = 2*m+2

    @cache
    def f(a, b):
        return symbol(tuple(sorted(rest+((a, b),))))

    def coeff(i, j):
        return sum((-1)**(i+j-u-v)*comb(i, u)*comb(j, v)*f(u, v)
                   for u in range(i+1) for v in range(j+1))

    # Crude joint bound 4+3(m-1) follows directly from all merges.
    # The extra upper orders must all cancel in the two-variable Newton basis.
    high = [coeff(i, n-i) for n in range(d+1, 3*m+2) for i in range(n+1)]
    assert not any(high)
    assert f(0, 0) == 0
    if not any(b for a, b in rest):
        assert coeff(d, 0) == (factorial(d)*factorial(2*m-2)
                                *prod(a for a, b in rest))
    print("depth", m, "others", rest, "vanishing checks", len(high), "C", coeff(d, 0))
    symbol.cache_clear()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert gaps((1, 2)) == -120 and gaps((1, 0, 2)) == 360
    print("gap counterexample", gaps((1, 2)), gaps((1, 0, 2)))
    for i in range(1, 7):
        check(i, ((1, 0),)*(i-1))
        if i > 1:
            check(i, ((-2, 3),)+((1, 1),)*(i-2))
    print("PASS")
