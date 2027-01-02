"""The continuum recursion behind the bracket numbers.

Write the points as Y = psi(sigma), sigma = 0, e, 2e, ..., and let
    w(Y) = d sigma / d Y   (density of points),     d = d/dY.
Then, in the notation of ../fourth/intervals.md,
    G_l     = e^(l-1) w^(-4(l-1))       gamma_l   + higher order,
    H_{n,p} = e^(m-1) w^(-4(m-1)-(b-1)) eta_{n,p} + higher order   (m = n+p),
both evaluated at the midpoint of the interval, with

    gamma_1 = 1,
    gamma_l = sum_{i+k=l} C(l-2,i-1) { l (ik + 2(i-k)^2) dw gamma_i gamma_k
                                       + (i^2-k^2)/2 * w (i gamma_i d gamma_k - k gamma_k d gamma_i) },
    eta_{1,p}   = (p+1)^(b-1) gamma_{p+1},
    eta_{n+1,p} = eta_{n,p+1} + sum_j C(p,j) { -(dw/2) [4i(2M^2-l^2) + 2l(b-5)(M^2-l^2)] eta_{n,j} gamma_l
                                               + (M^2-l^2) w (l gamma_l d eta_{n,j} - i eta_{n,j} d gamma_l) },
    i = n+j, l = p-j+1, M = i+l.

On the grid w is linear, dw = -2, and this is the integer recurrence for L_r.

Part 1 checks the recursion against the symbol S_r obtained by exact interpolation.
Part 2 specializes to w = (1-2Y)^a, i.e. to points that are (a+1)-th roots of an
arithmetic progression, and prints the polynomials L_r(a).
"""
import sys
from math import comb
import sympy as sp


def symbolic(R, b=5):
    """eta_{r,0} as polynomials in w0, w1, ... (w and its Y-derivatives)."""
    W = sp.symbols('w0:%d' % (R + 1))
    def d(expr):
        return sp.expand(sum(sp.diff(expr, W[k]) * W[k + 1] for k in range(R)))
    g = {1: sp.Integer(1)}
    for l in range(2, R + 1):
        s = 0
        for i in range(1, l):
            k = l - i
            s += comb(l - 2, i - 1) * (l * (i * k + 2 * (i - k)**2) * W[1] * g[i] * g[k]
                                        + sp.Rational(i * i - k * k, 2) * W[0]
                                        * (i * g[i] * d(g[k]) - k * g[k] * d(g[i])))
        g[l] = sp.expand(s)
    eta = {(1, p): (p + 1)**(b - 1) * g[p + 1] for p in range(R)}
    out = {1: eta[(1, 0)]}
    for n in range(1, R):
        for p in range(R - n):
            M = n + p + 1
            s = eta[(n, p + 1)]
            for j in range(p + 1):
                i, l = n + j, p - j + 1
                s += comb(p, j) * (-W[1] / 2 * (4 * i * (2 * M * M - l * l) + 2 * l * (b - 5) * (M * M - l * l))
                                   * eta[(n, j)] * g[l]
                                   + (M * M - l * l) * W[0] * (l * g[l] * d(eta[(n, j)]) - i * eta[(n, j)] * d(g[l])))
            eta[(n + 1, p)] = sp.expand(s)
        out[n + 1] = eta[(n + 1, 0)]
    return W, g, out


def check(R):
    import random
    from symbol import symbol
    W, g, out = symbolic(R)
    rng = random.Random(7)
    s, Y = sp.symbols('s Y')
    for r in range(2, R + 1):
        parts, coef = symbol(r, rng)
        c = {k: sp.Integer(rng.randint(-5, 5)) for k in range(2, r + 1)}
        target = sum(cf * sp.Mul(*[c[p + 1] for p in lam]) for lam, cf in zip(parts, coef))
        psi = s + sum(c[k] * s**k for k in c)
        # invert Y = psi(s) as a series, then w = ds/dY
        inv = Y
        for _ in range(r + 1):
            inv = sp.series(Y - (psi.subs(s, inv) - inv), Y, 0, r + 1).removeO()
        w = sp.diff(inv, Y)
        vals = {W[k]: sp.diff(w, Y, k).subs(Y, 0) for k in range(R + 1)}
        got = out[r].subs(vals)
        assert sp.simplify(got - target) == 0, (r, got, target)
        print("r =", r, ": recursion agrees with the interpolated symbol;",
              "eta has", len(sp.Poly(out[r], *W).terms()), "terms")
    for l in range(2, min(R, 4) + 1):
        print("gamma_%d =" % l, sp.factor(g[l]))
    for r in range(2, min(R, 4) + 1):
        print("eta_%d =" % r, sp.factor(out[r]))


def family(R, b=5):
    """L_r(a) for w = (1-2Y)^a:  d^k w = (-2)^k a(a-1)...(a-k+1)."""
    a = sp.Symbol('a')
    g = [0, sp.Integer(1)]
    for l in range(2, R + 1):
        s = 0
        for i in range(1, l):
            k = l - i
            s += comb(l - 2, i - 1) * g[i] * g[k] * (-2 * a * i * k - (3 * a + 1) * (i - k)**2)
        g.append(sp.expand(l * s))
    h = [(p + 1)**(b - 1) * g[p + 1] for p in range(R)]
    res = {1: h[0]}
    for n in range(1, R):
        nxt = []
        for p in range(R - n):
            M = n + p + 1
            s = h[p + 1]
            for j in range(p + 1):
                i, l = n + j, p - j + 1
                s += comb(p, j) * h[j] * g[l] * (a * (4 * i * (2 * M * M - l * l) + 2 * l * (b - 5) * (M * M - l * l))
                                                 - 2 * (a - 1) * (M * M - l * l) * (i - l))
            nxt.append(sp.expand(s))
        h = nxt
        res[n + 1] = h[0]
    return a, res


if __name__ == "__main__":
    mode = sys.argv[1]
    R = int(sys.argv[2])
    if mode == "check":
        check(R)
    else:
        a, res = family(R)
        for r in range(2, R + 1):
            p = sp.Poly(res[r], a)
            print("r =", r, " L_r(1) =", res[r].subs(a, 1), " degree", p.degree())
            print("   ", sp.factor(res[r]))
            roots = sp.Poly(res[r], a).nroots(n=12, maxsteps=200)
            print("    roots:", ", ".join(str(sp.N(z, 6)) for z in roots), flush=True)
