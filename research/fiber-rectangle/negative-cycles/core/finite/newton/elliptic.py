"""The moving elliptic curve of the trajectory  rho'' = 2 rho (1 - u rho).

With  E = rho'^2/2 - rho^2 + (2/3) u rho^3  (dE/du = (2/3) rho^3)  and  rho = -(3/u)(X - 1/6)  one has, at frozen u,

    (dX/du)^2 = 4 X^3 - g_2 X - g_3   up to terms from the motion of u,   g_2 = 1/3,   g_3 = -1/27 - (2/9) E u^2,

so the curve has j = 1728 / (1 - 729 g_3^2).  At u = +infinity the formal branch rho = 1/u - 1/u^3 + ... sits on the
isolated double point (g_3 = 1/27, j = infinity).  The script prints E u^2, g_3 and j along the real axis and along
the path to the complex zero u* of rho.
Usage:  python -B elliptic.py
"""
import numpy as np
from scipy.integrate import solve_ivp
from flow import coefficients, start, X0

U_STAR = -4.1267611463 + 1.3470708748j
(V, V1, V2), _ = start(coefficients(1))
u0 = 1 / (2 * np.sqrt(X0)) - np.sqrt(X0) + 7 * X0 ** 1.5
r0 = 2 * np.sqrt(V.real)


def rhs(t, y, ua, ub):
    d = ub - ua
    u = ua + d * t
    return [d * y[1], d * 2 * y[0] * (1 - u * y[0])]


def show(u, y):
    r, rp = y
    E = rp * rp / 2 - r * r + (2 / 3) * u * r ** 3
    g3 = -1 / 27 - (2 / 9) * E * u * u
    j = 1728 / (1 - 729 * g3 * g3)
    f = lambda z: "%.6f%+.6fi" % (z.real, z.imag) if abs(complex(z).imag) > 1e-12 else "%.6f" % complex(z).real
    print("u = %-22s E u^2 = %-22s g_3 = %-22s j = %s" % (f(u), f(E * u * u), f(g3), f(j)))


y = np.array([r0, -4 * V1.real], dtype=complex)
ua = u0
show(ua, y)
for ub in (12.0, 6.0, 3.0, 1.0, 0.9, 0.5, -1.0, -1.4):
    y = solve_ivp(rhs, [0, 1], y, args=(ua, ub), rtol=1e-13, atol=1e-16, method="DOP853").y[:, -1]
    ua = ub
    show(ua, y)
print("along the path 6 -> 3i -> -3+2i -> u*:")
y = np.array([r0, -4 * V1.real], dtype=complex)
ua = u0
for ub in (6.0, 3j, -3 + 2j, U_STAR):
    y = solve_ivp(rhs, [0, 1], y, args=(ua, ub), rtol=1e-13, atol=1e-16, method="DOP853").y[:, -1]
    ua = ub
    show(ua, y)
print("at u*: rho = %.1e, rho' = %.8f%+.8fi" % (abs(y[0]), y[1].real, y[1].imag))
