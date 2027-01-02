"""Four exact checks used in README.md (sections 7 and 8).

1. Cospectrality: for a code C and a coset C+v with separation degree d >= 3, the two signed
   complete graphs have the same characteristic polynomial, although their numbers of negative
   cycles differ at length 3d/2 (cycles.py).
2. Krawtchouk average: the mean of chi_w(s) over balanced s in {+-1}^h, |w| = d, equals
   (-1)^(d/2) C(h/2,d/2)/C(h,d) for d even and 0 for d odd.
3. Integrability test for f_t = -8 f f_xxx + 4 f_x f_xx: the density f^(-1/3) is not conserved.
4. Linear part of eta_r: the coefficient of w_0^(r-2) w_(r-1) equals
   lambda_r (r^2-1) (nabla^(r-1) Q_b)(r),  Q_b(m) = (m^(b-1)-1)/(m^2-1),  and vanishes iff r >= b-1.
"""
from itertools import product, combinations
from math import comb
from fractions import Fraction
import sympy as sp


def span(gens, h):
    words = {tuple([0] * h)}
    for g in gens:
        words |= {tuple((a + b) % 2 for a, b in zip(w, g)) for w in words}
    return sorted(words)


def graph(words, h):
    """rows pairwise -1, columns pairwise +1, row i / column j sign (-1)^(bit)."""
    n = len(words)
    A = sp.zeros(h + n, h + n)
    for i in range(h):
        for k in range(h):
            if i != k:
                A[i, k] = -1
    for j in range(n):
        for k in range(n):
            if j != k:
                A[h + j, h + k] = 1
        for i in range(h):
            A[i, h + j] = A[h + j, i] = (-1) ** words[j][i]
    return A


def cospectral():
    x = sp.Symbol('x')
    cases = [("even weight, h=4", 4, [(1, 1, 0, 0), (0, 1, 1, 0), (0, 0, 1, 1)], (1, 0, 0, 0)),
             ("dual {0,11110}, h=5", 5, [(1, 1, 0, 0, 0), (0, 1, 1, 0, 0), (0, 0, 1, 1, 0), (0, 0, 0, 0, 1)],
              (1, 0, 0, 0, 0)),
             ("even weight, h=6", 6, [tuple(1 if k in (i, i + 1) else 0 for k in range(6)) for i in range(5)],
              (1, 0, 0, 0, 0, 0))]
    for name, h, gens, v in cases:
        C = span(gens, h)
        Cv = [tuple((a + b) % 2 for a, b in zip(w, v)) for w in C]
        p1 = graph(C, h).charpoly(x).as_expr()
        p2 = graph(Cv, h).charpoly(x).as_expr()
        print(name, ": vertices", h + len(C), " same characteristic polynomial:", sp.expand(p1 - p2) == 0)
        print("   ", sp.factor(p1))


def krawtchouk():
    ok = True
    for h in (4, 6, 8, 10):
        bal = [s for s in product((1, -1), repeat=h) if sum(s) == 0]
        for d in range(1, h + 1):
            w = range(d)
            mean = Fraction(sum(sp.prod([s[i] for i in w]) for s in bal), len(bal))
            pred = Fraction((-1) ** (d // 2) * comb(h // 2, d // 2), comb(h, d)) if d % 2 == 0 else 0
            ok &= (mean == pred)
    print("Krawtchouk average equals (-1)^(d/2) C(h/2,d/2)/C(h,d) for h = 4,6,8,10, all d:", ok)


def integrability():
    x = sp.Symbol('x')
    f = sp.Function('f')(x)
    F = -8 * f * f.diff(x, 3) + 4 * f.diff(x) * f.diff(x, 2)
    for A, B, name in [(-8, 4, "ours"), (-9, 3, "b = -a/3")]:
        F = A * f * f.diff(x, 3) + B * f.diff(x) * f.diff(x, 2)
        rho_t = sp.diff(f ** sp.Rational(-1, 3), f) * F
        # Euler operator: sum (-d/dx)^k d/d f_k
        E = sum((-1) ** k * sp.diff(sp.diff(rho_t, f.diff(x, k) if k else f), x, k) for k in range(4))
        print("f_t = %d f f_xxx + %d f_x f_xx (%s): Euler derivative of d/dt f^(-1/3) =" % (A, B, name),
              sp.simplify(E))


def linear():
    from field import symbolic
    for b in (5, 7, 9):
        R = 9
        W, g, out = symbolic(R, b)
        Q = lambda m: sum(m ** (2 * k) for k in range((b - 1) // 2))
        lam, got, want = {2: 2}, [], []
        for r in range(2, R + 1):
            if r > 2:
                lam[r] = -r * (r - 2) * lam[r - 1]
            got.append(sp.Poly(out[r], *W).coeff_monomial(W[r - 1] * W[0] ** (r - 2)))
            nabla = sum((-1) ** k * comb(r - 1, k) * Q(r - k) for k in range(r))
            want.append(lam[r] * (r * r - 1) * nabla)
        print("b =", b, ": linear coefficients e_2..e_9 =", got, " formula agrees:", got == want,
              " zero exactly for r >= b-1:", all((e == 0) == (r >= b - 1) for r, e in zip(range(2, R + 1), got)))


if __name__ == "__main__":
    linear()
    cospectral()
    krawtchouk()
    integrability()
