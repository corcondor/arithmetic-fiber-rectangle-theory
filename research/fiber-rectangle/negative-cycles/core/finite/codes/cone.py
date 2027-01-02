"""Tangent cone of the bracket polynomial of G_r at the arithmetic progression 0,1,...,r,
written in the second differences d_k = Y_{k-1} - 2 Y_k + Y_{k+1}."""
import sympy as sp, sys
from bracket import poly

def cone(r, b=5):
    Y, P = poly(r, b)
    e = sp.Symbol('e')
    d = sp.symbols('d1:%d' % r)
    sub = {Y[i]: i + e * sum((i - k) * d[k - 1] for k in range(1, i)) for i in range(r + 1)}
    Q = sp.Poly(sp.expand(P.subs(sub)), e)
    coeffs = Q.all_coeffs()[::-1]
    low = next(i for i, c in enumerate(coeffs) if c != 0)
    return d, low, sp.factor(coeffs[low])

if __name__ == "__main__":
    R = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    for r in range(2, R + 1):
        d, low, T = cone(r)
        print("r =", r, " multiplicity at the progression:", low)
        print("  tangent cone:", T)
        print("  value at d = (2,...,2) times (-1)^(r-1):", (-1)**(r-1) * T.subs({x: 2 for x in d}), flush=True)
