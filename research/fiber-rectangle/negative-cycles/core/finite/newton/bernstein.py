"""The polynomial that carries the whole array h_{n,p} of one total degree m = n+p:

    P_m(xi) = sum_p C(m-1,p) h_{m-p,p} (1-xi)^(m-1-p) xi^p,      P_m(0) = L_m,   P_m(1) = m^4 g_m.

It satisfies  dP_m/dxi = -(m-1) sum_{l>=1} C(m-2,l-1) g_l c(m-l,l) xi^(l-1) P_{m-l}(xi)
(c(i,l) = 2i(4i^2+8il+2l^2)), so (-1)^(m-1) P_m has nonnegative Taylor coefficients at xi = 1.
This script checks both statements and lists the real zeros of P_m in (0,1).
Usage: python bernstein.py M
"""
import sys
from math import comb
import mpmath as mp


def arrays(R, b=5):
    g = [0, 1]
    for l in range(2, R + 1):
        g.append(l * sum(comb(l - 2, i - 1) * g[i] * g[l - i] * (-2 * i * (l - i) - 4 * (2 * i - l) ** 2)
                         for i in range(1, l)))
    H = {1: [(p + 1) ** (b - 1) * g[p + 1] for p in range(R)]}
    for n in range(1, R):
        h, nxt = H[n], []
        for p in range(R - n):
            s = h[p + 1]
            for j in range(p + 1):
                i, l = n + j, p - j + 1
                s += comb(p, j) * h[j] * g[l] * 2 * i * (4 * i * i + 8 * i * l + 2 * l * l)
            nxt.append(s)
        H[n + 1] = nxt
    return g, H


def pmul(x, y):
    out = [0] * (len(x) + len(y) - 1)
    for i, u in enumerate(x):
        if u:
            for j, v in enumerate(y):
                out[i + j] += u * v
    return out


def poly_in_eta(m, H):
    """coefficients of P_m in eta = xi - 1 (low to high)."""
    out = [0] * m
    for p in range(m):
        # (1-xi)^(m-1-p) xi^p = (-eta)^(m-1-p) (1+eta)^p
        co = comb(m - 1, p) * H[m - p][p] * (-1) ** (m - 1 - p)
        for k in range(p + 1):
            out[m - 1 - p + k] += co * comb(p, k)
    return out


if __name__ == "__main__":
    M = int(sys.argv[1])
    g, H = arrays(M)
    mp.mp.dps = 60
    P = {m: poly_in_eta(m, H) for m in range(1, M + 1)}
    ok_sign = all(all((-1) ** (m - 1) * c >= 0 for c in P[m]) for m in P)
    # derivative identity
    ok_ode = True
    for m in range(2, min(M, 14) + 1):
        lhs = [k * P[m][k] for k in range(1, m)]
        rhs = [0] * (m - 1)
        for l in range(1, m):
            xi_pow = [comb(l - 1, k) for k in range(l)]           # (1+eta)^(l-1)
            term = pmul(xi_pow, P[m - l])
            f = -(m - 1) * comb(m - 2, l - 1) * g[l] * 2 * (m - l) * (4 * (m - l) ** 2 + 8 * (m - l) * l + 2 * l * l)
            for k, c in enumerate(term):
                rhs[k] += f * c
        ok_ode &= (lhs == rhs)
    print("(-1)^(m-1) P_m has nonnegative coefficients in (xi-1), m <= %d:" % M, ok_sign)
    print("derivative identity holds, m <= %d:" % min(M, 14), ok_ode)
    print("m  sign(L_m)  degree  zeros in (0,1)  real zeros  smallest zeros in (0,1)")
    for m in range(2, M + 1):
        co = [mp.mpf(c) for c in P[m]]
        scale = max(abs(c) for c in co)
        co = [c / scale for c in co]
        mp.mp.dps = 60 + 4 * m
        roots = mp.polyroots(co[::-1], maxsteps=2000, extraprec=400 + 40 * m)
        real = sorted(mp.re(z) + 1 for z in roots if abs(mp.im(z)) < mp.mpf(10) ** (-25))
        inside = [x for x in real if 0 < x < 1]
        L = P[m] and sum(c * (-1) ** k for k, c in enumerate(P[m]))
        print(m, "+" if L > 0 else "-", m - 1, len(inside), len(real), [mp.nstr(x, 6) for x in inside[:3]], flush=True)
