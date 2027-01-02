"""Singularities of the trajectory in the action plane that are visible from Re q = +infinity.

The expansion  w^2 B = sum_m a_m y_m(q)  of ../oscillation/branch.md continues along paths on which q moves to the
left.  The matching upper bound (H) needs that no singularity of rho(u(q)) other than q* and its conjugate is met
before Re q = -kappa*.  This script follows u(q) along horizontal lines Im q = eta, 0 < eta <= 9, from Re q = Q(6)
down to Re q = -9 and reports (i) where neighbouring lines stop agreeing (a branch point of u(q) lies between
them) and (ii) the first real pole of rho on the real axis and its action.  Plain double precision, no certificate.
Usage:  python -B sheet.py
"""
import warnings
import numpy as np
from scipy.integrate import solve_ivp
from flow import coefficients, start, X0

warnings.filterwarnings("ignore")
(V, V1, V2), _ = start(coefficients(1))
u0 = 1 / (2 * np.sqrt(X0)) - np.sqrt(X0) + 7 * X0 ** 1.5
q0 = 1.5 * X0 ** (-1 / 3) - X0 ** (2 / 3) + (128 / 15) * X0 ** (5 / 3)
r0 = 2 * np.sqrt(V.real)


def ru(u, y):
    r, rp, q = y
    return [rp, 2 * r * (1 - u * r), (4 * r) ** (1 / 3)]


s = solve_ivp(ru, [u0, 6.0], [r0, -4 * V1.real, q0], rtol=1e-13, atol=1e-16, method="DOP853")
rho6, rhop6, Q6 = s.y[:, -1]
print("rho(6) = %.12f, rho'(6) = %.12f, Q(6) = %.10f" % (rho6, rhop6, Q6))

# (ii) the real axis: switch to v = rho^(-1/2), which has a simple zero at a double pole of rho
s = solve_ivp(ru, [6.0, -1.0], [rho6, rhop6, Q6], rtol=1e-13, atol=1e-16, method="DOP853")
r, rp, q = s.y[:, -1]


def rv(u, y):
    v, vp, q = y
    return [vp, 3 * vp * vp / v - v + u / v, 4 ** (1 / 3) * v ** (-2 / 3)]


ev = lambda u, y: y[0] - 1e-6
ev.terminal = True
s = solve_ivp(rv, [-1.0, -6.0], [r ** -0.5, -0.5 * r ** -1.5 * rp, q], rtol=1e-13, atol=1e-16, method="DOP853", events=ev)
u, (v, vp, q) = s.t[-1], s.y[:, -1]
tau = v / vp
print("first real pole of rho: u_0 = %.8f (rho ~ -3/(u_0 (u-u_0)^2): check v'^2 = %.6f, -u_0/3 = %.6f)" % (u - tau, vp * vp, -(u - tau) / 3))
print("action at the pole: q_0 = %.6f     (for comparison Re q* = -1.608029)" % (q - 4 ** (1 / 3) * 3 * tau ** (1 / 3) / vp ** (2 / 3)))

# (i) horizontal lines in the q-plane
base = np.array([6.0, rho6, rhop6, (4 * rho6) ** (1 / 3)], dtype=complex)


def rq(t, y, qa, qb):
    u, r, rp, w = y
    d = qb - qa
    return [d / w, d * rp / w, d * 2 * r * (1 - u * r) / w, d * rp / (3 * r)]


big = lambda t, y, qa, qb: abs(y[1]) - 1e7
big.terminal = True
QL, ETA = -9.0, 9.0
stations = np.arange(7.5, QL - 1e-9, -0.125)
etas = np.arange(0.025, ETA + 0.01, 0.05)
vert = solve_ivp(rq, [0, 1], base, args=(Q6, Q6 + 1j * (ETA + 0.05)), rtol=1e-12, atol=1e-15, method="DOP853", dense_output=True)
U = np.full((len(etas), len(stations)), np.nan, dtype=complex)
for k, eta in enumerate(etas):
    qa, qb = Q6 + 1j * eta, QL + 1j * eta
    s = solve_ivp(rq, [0, 1], vert.sol(eta / (ETA + 0.05)), args=(qa, qb), rtol=1e-11, atol=1e-14, method="DOP853",
                  dense_output=True, events=[big])
    for j, st in enumerate(stations):
        t = (st - Q6) / (QL - Q6)
        if t <= s.t[-1]:
            U[k, j] = s.sol(t)[0]
print("%d lines, Im q = %.3f .. %.3f, followed to Re q = %.1f" % (len(etas), etas[0], etas[-1], QL))
n = 0
for k in range(len(etas) - 1):
    d = np.abs(U[k + 1] - U[k])
    bad = np.where(~(d < 0.5))[0]
    if len(bad):
        j = bad[0]
        kind = "line ends at the real pole" if np.isnan(d[j]) else "neighbouring lines split"
        if not np.isnan(d[j]) or n == 0:
            print("   between Im q = %.3f and %.3f near Re q = %.3f: %s (u = %s just before)" % (etas[k], etas[k + 1], stations[j], kind, np.round(U[k, j - 1], 3)))
        n += np.isnan(d[j])
print("   (%d lines with Im q < 0.5 end near the real pole: |rho| > 1e7)" % n)
