"""Symbolic checks of the two top coefficients. Python 3.10+ and SymPy.

The exceptional seed is recovered from the cyclic Brown polynomial of
the fourth note, including the ordinary Lie and companion checks.
"""
from itertools import permutations
from pathlib import Path
import sys
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "fourth"))
from seeds import gap_polynomials, dynkin, companion, verify_lie

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

x, y, z, w, q, r, s, t = sp.symbols("x y z w q r s t")
n, a = sp.symbols("n a")
E = gap_polynomials()["E"]


def left(h, c, ids, xs, qs):
    """Half-bracket convention, U has charge q, partial adds 1/2."""
    i = ids[0]
    u, v = xs[i], qs[i]+sp.Rational(h[0], 2)
    ans = c*u**h[0]
    for i, m in zip(ids[1:], h[1:]):
        e = qs[i]+sp.Rational(m, 2)
        ans *= xs[i]**m*(u*e-xs[i]*v)
        u, v = u+xs[i], v+e+1
    return ans


def seed_check():
    verify_lie(E)
    K = companion(E)
    verify_lie(K)
    print("E and companion: ordinary Lie expansions verified,", len(E), len(K), "words")
    # To exceed degree 8, a slot must have power >=6 and have enough
    # brackets above it. Only 11 position/word choices need expanding.
    residual, variation, count = 0, 0, 0
    for h, c in dynkin(E):
        for j, e in enumerate(h):
            ids = (1, 2, 3)
            slot = ids[:j]+(0,)+ids[j:]
            variation += left(h, c, slot, (x, 1, 1, 1), (q, 0, 0, 0))
            if e+3-max(j-1, 0) <= 8:
                continue
            count += 1
            for p in permutations(ids):
                slot = p[:j]+(0,)+p[j:]
                residual += left(h, c, slot, (x, y, z, w), (q, r, s, t))
    assert count == 11
    assert sp.Poly(residual, x, q).total_degree() <= 8
    f = sp.Poly(variation, x)
    assert f.degree() == 8 and f.nth(8) == 2 and f.nth(7) == -111-45*q
    assert f.eval(1).subs(q, 0) == 4*(-430)
    print("E: partial degree <=8 (11 surviving choices before symmetrization)")
    print("E: C = 2, T(q) = -111-45*q, equal = -430")


def u(n, q):
    return n*(n-1)-2*a*(n-1)*(q+1)/(2*n+a-4)


def v(n, q):
    return n*(n-1)-45-45*(q+1)/(n-2)


def det_check():
    for excess, formula in [(a, u), (0, v)]:
        b, delta = 2*n+excess-1, 2*n+2*excess
        step = ((q+b)*formula(n, q)-(q+1)*formula(n, q+2)
                +2*n*(q+b)-delta*(1+q))
        assert sp.cancel(step-(b-1)*formula(n+1, q)) == 0
        e = lambda r: -(111+45*r)/sp.Integer(2)
        # The difference T_H/(C_E C_n) - C_H/(C_E C_n)*T_F/C_F.
        det = ((b+q)*(formula(n, q)+e(q+b+1)+8*n)
               -(7+q)*(e(q)+formula(n, q+8)+4*delta)
               -(b-7)*formula(n+4, q))
        if excess == a:
            p = (15*a**3+90*a**2*n-28*a**2+180*a*n**2-240*a*n
                 -304*a+120*n**3-240*n**2-480*n+960)
            want = -3*(a+2*q+2*n+6)*p/(2*(a+2*n-4)*(a+2*n+4))
            assert sp.cancel(det-want) == 0
            p2 = sp.Poly(p.subs({n:n+2, a:a+1}), n, a)
            assert min(p2.coeffs()) > 0 and p2.nth(0, 0) > 0
            # At n=1 start directly with u=0, even for a=2.
            start = ((a+1+q)*(e(q+a+2)+8)-(7+q)*(e(q)+8+8*a)
                     -(a-6)*u(sp.Integer(5), q))
            want1 = -3*(a+2*q+8)*(15*a**2+92*a-180)/(2*(a+6))
            assert sp.cancel(start-want1) == 0
            assert sp.cancel(u(sp.Integer(2), q)+2*q) == 0
            print("All a>=1: step, exceptional start, and determinant verified")
        else:
            want = -90*(n-4)*(q+n+3)*(n*n+2*n+4)/((n-2)*(n+2))
            assert sp.cancel(det-want) == 0
            assert sp.cancel(v(sp.Integer(4), q)-e(q)) == 0
            print("a=0: step, start, and determinant verified, n=4 bracket [E,E] vanishes")


if __name__ == "__main__":
    seed_check()
    det_check()
    print("PASS")
