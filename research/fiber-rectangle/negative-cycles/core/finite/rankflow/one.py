"""One original distance measure, calibrated without an equal tuple."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement, permutations
from math import comb, factorial, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "squareprobe"))
from hooks import input_poly, orbit


def at(m, pol, law):
    k, h = m+1, 4*m+2
    s = 3 if m == 2 else m+2
    D = (-1)**k * 2**(2*m+1) * m*m * factorial(m-1)
    mult = {2*j-h: comb(h, j) for j in range(law, h+1, 2) if 2*j != h}
    A = sum(comb(n, k)*q**h for q, n in mult.items())
    assert A > 0

    @cache
    def powers(n):
        return sum(count*q**n for q, count in mult.items())

    @cache
    def distinct(a):
        # Fix the first label, then exclude collisions with each other position.
        if not a:
            return 1
        r = list(a[1:])
        v = powers(a[0])*distinct(tuple(r))
        for i, b in enumerate(r):
            v -= distinct(tuple(sorted(r[:i]+[a[0]+b]+r[i+1:])))
        return v

    def assignments(marks):
        # Only unequal tuples in the constant term of B.
        assert len(set(marks)) >= 2
        value = 0
        for a, coeff in pol.items():
            value += coeff * sum(prod(x**j for x, j in zip(marks, b))
                                 for b in set(permutations(a)))
        return D * prod(x*x for x in marks) * value

    B0 = Q(0)
    for t in combinations_with_replacement(mult, k):
        if t[0] != t[-1]:
            multiplicity = prod(comb(mult[q], count)
                                for q, count in Counter(t).items())
            if multiplicity:
                B0 += multiplicity*assignments(t)
    # Coefficients of the paired variable via injections, with 1 or 2
    # distinguished slots. A separate constant-term check is done below.
    J = [Q(0)]*(h+1)
    for a, coeff in pol.items():
        weight = Q(coeff*D*orbit(a), factorial(k))
        b = tuple(j+2 for j in a)
        for i, n in enumerate(b):
            r = b[:i]+b[i+1:]
            J[n] += weight*(1+(-1)**n)*distinct(r)
            for j, l in enumerate(r):
                J[n+l] += weight*(-1)**l*distinct(r[:j]+r[j+1:])
    assert not any(J[1::2])
    assert not any(J[2*s+1:])

    # cosh^h y tanh^(2r) y = sinh^(2r) y cosh^(h-2r) y.
    def piece(r):
        return sum(J[n]*sum(
            (-1)**a*comb(2*r, a)*comb(h-2*r, b)*(h-2*(a+b))**n
            for a in range(2*r+1) for b in range(h-2*r+1))
            for n in range(2, h+1, 2)) / 2**h

    ell = [piece(i) for i in range(h//2+1)]
    assert all(not v for v in ell[s+1:])
    if m == 2:
        expected = factorial(6)*D*(powers(2)**2-11*powers(4))
    else:
        cm = prod(range(1, 2*m-2, 2))
        top = Q((4*m-1)*cm, m*(2*m+1))*(
            2 + Q((-4)**(m-1), comb(2*m-2, m-1)))
        expected = Q(factorial(2*s)*D*top*distinct((2,)*(m-1)), factorial(m-1))
    assert ell[s] == expected and (ell[s] > 0) == (m >= 3)
    B = B0 + ell[0]
    v = -B/ell[s]
    print("depth", m, "EO"[law], "s", s, "A", A)
    print("cutoff", ell[s], "B", B, "v", v)

    # After fixing v, compare to the full constant term by injections.
    J[0] = sum(Q(coeff*D*orbit(a), factorial(k))
               * distinct(tuple(j+2 for j in a)) for a, coeff in pol.items())
    ell[0] += J[0]
    diag = ell[0] + v*ell[s] + v*v*ell[s+1]
    assert diag == J[0]-B0
    reconstructed = diag / (A*(-1)**k*8*m*factorial(m))
    print("reconstructed", reconstructed)
    return ell, reconstructed


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for m, L in ((2, -36), (3, 1728), (4, 144000)):
        pol = input_poly(m)
        e, ve = at(m, pol, 0)
        o, vo = at(m, pol, 1)
        assert ve == vo == L
        assert e[1:] == o[1:]
        h = 4*m+2
        assert e[0]-o[0] == -Q(2**(h+1)*factorial(h)*(h-2)*factorial(m)*L, m+1)
    print("PASS")


if __name__ == "__main__":
    main()
