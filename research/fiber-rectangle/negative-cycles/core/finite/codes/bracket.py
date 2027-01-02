"""The polynomial of G_r = ad_A^{r-1} B (weights 3 and b) on the points Y_0..Y_r,
from the interval derivations of ../fourth/intervals.md, and its factorization."""
import sympy as sp, sys

def poly(r, b=5):
    n = r + 2                       # indices 0..r and the sentinel
    Y = sp.symbols('Y0:%d' % (r + 1))
    U = {(i, j): sp.Symbol('U_%d_%d' % (i, j)) for i in range(n) for j in range(i + 1, n)}
    gens = list(U.values())
    def mat(power):
        M = sp.zeros(n, n)
        for (i, j), s in U.items():
            if j < n - 1: M[i, j] = (Y[j] - Y[i])**power * s
        return M
    Um = sp.zeros(n, n)
    for (i, j), s in U.items(): Um[i, j] = s
    def deriv(C):                   # images of the generators under D_C
        K = (C * Um - Um * C).applyfunc(sp.expand)
        return {U[k]: K[k] for k in U}
    DA, DB = deriv(mat(2)), deriv(mat(b - 1))
    def apply(Dv, f):
        return sp.expand(sum(sp.diff(f, g) * Dv[g] for g in gens))
    def bracket(D1, D2):
        return {g: sp.expand(apply(D1, D2[g]) - apply(D2, D1[g])) for g in gens}
    D = DB
    for _ in range(r - 1): D = bracket(DA, D)
    E = {U[(i, j)]: (1 if j == i + 1 else 0) for (i, j) in U}
    return Y, sp.expand(D[U[(0, n - 1)]].subs(E))

if __name__ == "__main__":
    R = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    x = sp.Symbol('x')
    for r in range(2, R + 1):
        Y, P = poly(r)
        print("r =", r, " degree", sp.Poly(P, *Y).total_degree(), " terms", len(P.as_ordered_terms()))
        print("  factor:", sp.factor(P), flush=True)
        ap = {Y[i]: i for i in range(r + 1)}
        print("  value on 0,1,...,r:", P.subs(ap))
