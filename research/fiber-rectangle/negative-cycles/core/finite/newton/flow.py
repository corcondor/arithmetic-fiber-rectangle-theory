"""The flow function V(x) = sum_l g_l x^l/(l-1)! on its second sheet, and the constant Theta*.

For the family parameter a (a = 1 is the actual grid) the numbers g_l satisfy
g_l = l sum C(l-2,i-1) g_i g_k (-2a ik - (3a+1)(i-k)^2), which is the ODE (theta = x d/dx)

    (theta - 1) V = theta[(4a+2)(theta V)^2 - (6a+2) V theta^2 V],   V = x - ... ,
    i.e.  theta^3 V = ((2a+2) theta V theta^2 V - theta V + V) / ((6a+2) V).

The series is divergent (Gevrey 2); on x > 0 it is summed by optimal truncation at x = 2e-4
and continued by the ODE.  The script continues V along the positive axis to radius r, then
counter-clockwise through the negative axis onto the second sheet, finds the first zero x* of
V there, and evaluates

    Theta* = kappa^(-1/3) [ 3 x*^(-1/3) + int_0^{x*} (x^(-1/3) - V^(-1/3)) dx/x ],  kappa = 6a+2.

The prediction tested in predict.py is  L_m / Pi_m ~ Re[C m^k exp(Theta* m^(1/3))].
Usage:  python -B flow.py
"""
from math import comb
import numpy as np
import mpmath as mp
from scipy.integrate import solve_ivp

mp.mp.dps = 40
X0 = 2e-4


def coefficients(a, n=120):
    g = [0, 1]
    for l in range(2, n + 1):
        g.append(l * sum(comb(l - 2, i - 1) * g[i] * g[l - i] * (-2 * a * i * (l - i) - (3 * a + 1) * (2 * i - l) ** 2)
                         for i in range(1, l)))
    return g


def start(g):
    x, out, prev = mp.mpf(X0), [mp.mpf(0)] * 3, None
    for l in range(1, len(g)):
        t = mp.mpf(g[l]) * x ** l / mp.factorial(l - 1)
        if prev is not None and abs(t) > abs(prev):
            break
        for k in range(3):
            out[k] += t * l ** k
        prev = t
    return [complex(t) for t in out], float(abs(prev))


def rhs(tt, y, a, sa, sb):
    V, V1, V2, W, J = y                       # W = V^(-1/3) on the continuous branch, J = int (x^(-1/3) - W) ds
    d = sb - sa
    s = sa + d * tt
    return [d * V1, d * V2, d * ((2 * a + 2) * V1 * V2 - V1 + V) / ((6 * a + 2) * V), -d * W * V1 / (3 * V),
            d * (np.exp(-s / 3) - W)]


def go(y, a, sa, sb):
    sol = solve_ivp(rhs, [0, 1], y, args=(a, sa, sb), rtol=1e-12, atol=1e-16, method="DOP853")
    assert sol.status == 0, sol.message
    return sol.y[:, -1]


def constant(a, verbose=True):
    kappa = 6 * a + 2
    (V, V1, V2), err = start(coefficients(a))
    # near 0:  G = 1 - (2a+2) x + ...,  so  x^(-1/3) - V^(-1/3) ~ -((2a+2)/3) x^(2/3)
    y0 = np.array([V, V1, V2, V ** (-1 / 3), -((2 * a + 2) / 2) * X0 ** (2 / 3)], dtype=complex)
    best = None
    for r in np.linspace(0.6, 1.4, 17) * 0.0114 * 8 / kappa:
        ya = go(y0, a, np.log(X0), np.log(r))
        for phi in np.radians(np.arange(288, 318, 2.0)):
            yy = go(ya, a, np.log(r), np.log(r) + 1j * phi)
            if best is None or abs(yy[0]) / r < best[0]:
                best = (abs(yy[0]) / r, np.log(r) + 1j * phi, yy)
    _, s, yy = best
    for _ in range(25):                        # damped Newton steps towards the zero
        ds = -0.6 * yy[0] / yy[1]
        yy = go(yy, a, s, s + ds)
        s += ds
    V, V1, V2, W, J = yy
    ds = -V / V1
    s_star = s + ds
    J_star = J + np.exp(-s / 3) * ds + 1.5 * V * W / V1     # int V^(-1/3) ds over the last step, V linear
    theta = kappa ** (-1 / 3) * (3 * np.exp(-s_star / 3) + J_star)
    if verbose:
        print("a = %d: truncation error of the start %.1e" % (a, err))
        print("   zero on the second sheet: |x*| = %.7f, arg x* = %.4f degrees" % (np.exp(s_star.real), np.degrees(s_star.imag)))
        print("   there theta V = %.6f%+.6fi, theta^2 V = %.6f%+.6fi" % (V1.real, V1.imag, V2.real, V2.imag))
        print("   Theta* = %.5f %+.5f i   (leading term alone: %.5f %+.5f i)" % (
            theta.real, theta.imag, (kappa ** (-1 / 3) * 3 * np.exp(-s_star / 3)).real, (kappa ** (-1 / 3) * 3 * np.exp(-s_star / 3)).imag))
        print("   predicted decay rate %.4f, frequency %.4f, spacing of sign changes in m^(1/3): %.4f" % (
            -theta.real, abs(theta.imag), np.pi / abs(theta.imag)))
    return theta


if __name__ == "__main__":
    for a in (1, 2, 3):
        constant(a)
