"""First correction to the leading term, from the WKB expansion of the eigenfunctions of ../oscillation/branch.md.

There  w^2 B = sum_m a_m y_m(q),   y''' + (q/3 + a) y' + (m + 1/3 + b) y = 0,   a = -16 h^2 - 5 h' + 2/w^2 - q/3,
h = d log w / dq,  w = (4 rho)^(1/3),  dq = w du.  With lambda = m^(1/3), outside the turning region

    y_m = H_m(q) exp( -(1/(3 lambda)) int_q^inf a dq' + O(lambda^-2) ),   H_m(q)/H_m(0) = exp(-lambda q + q^2/(18 lambda) + ...),

and near the zero u* of rho:  int_q^inf a dq' = 1/(4T) + A + o(1),  T = q - q*.   The term 1/(4T) belongs to the
turning profile; the constant gives

    R_m = 2 Re[ b* m^(-3/4) exp(q* lambda - gamma_1/lambda) (1 + O(lambda^(-3/2))) ],   gamma_1 = q*^2/18 - A/3.

In u:  a = [ (4/9)(rho'/rho)^2 + (10/3) u rho - 4/3 ] / w^2 - q/3.
The script evaluates A (finite part) along the path  +inf -> 6 -> 3i -> -3+2i -> u*  and prints gamma_1.
Usage:  python -B correction.py
"""
import numpy as np
from scipy.integrate import solve_ivp
from flow import coefficients, start, X0

U_STAR = -4.1267611463 + 1.3470708748j      # ../oscillation/Certificate.md (rounded)
Q_STAR = -1.6080289004 + 6.2606584930j

(V, V1, V2), _ = start(coefficients(1))
# expansions at x -> 0 of u = 1/(2 sqrt x) - (1/4) int (V^-1/2 - x^-1/2) dx/x and of q = Theta(x), from V = x - 4x^2 + 96x^3 - ...
u0 = 1 / (2 * np.sqrt(X0)) - np.sqrt(X0) + 7 * X0 ** 1.5
q0 = 1.5 * X0 ** (-1 / 3) - X0 ** (2 / 3) + (128 / 15) * X0 ** (5 / 3)


def a_of(u, r, rp, w, q):
    return ((4 / 9) * (rp / r) ** 2 + (10 / 3) * u * r - 4 / 3) / w ** 2 - q / 3


def rhs(t, y, ua, ub):
    r, rp, w, q, S = y
    d = ub - ua
    u = ua + d * t
    return [d * rp, d * 2 * r * (1 - u * r), d * w * rp / (3 * r), d * w, d * w * a_of(u, r, rp, w, q)]


def go(y, ua, ub):
    s = solve_ivp(rhs, [0, 1], y, args=(ua, ub), rtol=1e-13, atol=1e-16, method="DOP853")
    assert s.status == 0
    return s.y[:, -1]


r0 = 2 * np.sqrt(V.real)
y = np.array([r0, -4 * V1.real, (4 * r0) ** (1 / 3), q0, 0], dtype=complex)
a0 = a_of(u0, y[0], y[1], y[2], y[3])
tail = (a0 * q0 ** 2).real / q0                     # a ~ c/q^2 at infinity:  int_q0^inf a dq = c/q0
print("start u = %.3f, q = %.4f: a = %.3e, a q^2 = %.4f, tail of the integral %.5f" % (u0, q0, a0.real, (a0 * q0 ** 2).real, tail))
for ua, ub in ((u0, 6.0), (6.0, 3j), (3j, -3 + 2j)):
    y = go(y, ua, ub)
ua = -3 + 2j
direction = (U_STAR - ua) / abs(U_STAR - ua)
rows = []
for tau in (0.20, 0.14, 0.10, 0.07, 0.05, 0.035, 0.025, 0.015, 0.01, 0.006, 0.004, 0.0025):
    ub = U_STAR - tau * direction
    y = go(y, ua, ub)
    ua = ub
    d = ub - U_STAR
    T = 0.75 * y[2] * d * (1 + d * d / 45)          # T = q - q* = int_{u*}^{u} w du, from rho = rho'(u*) (d + d^3/3 + ...)
    val = -y[4] + tail - 1 / (4 * T)                # int_q^inf a dq' - 1/(4T)
    rows.append((tau, val))
    qz = y[3] - T
    print("distance %.3f from u*: int_q^inf a - 1/(4T) = %.6f%+.6fi   (q* from this state: %.9f%+.9fi)" % (tau, val.real, val.imag, qz.real, qz.imag))
taus = np.array([r[0] for r in rows])
vals = np.array([r[1] for r in rows])
for nb in (4, 5, 6):
    basis = np.array([taus ** e for e in (0, 2 / 3, 4 / 3, 5 / 3, 2, 8 / 3)][:nb]).T
    coef = np.linalg.lstsq(basis.astype(complex), vals, rcond=None)[0]
    print("extrapolation with %d terms: A = %.5f%+.5fi" % (nb, coef[0].real, coef[0].imag))
A = coef[0]
g1 = Q_STAR ** 2 / 18 - A / 3
print("q*^2/18 = %.5f%+.5fi" % ((Q_STAR ** 2 / 18).real, (Q_STAR ** 2 / 18).imag))
print("gamma_1 = q*^2/18 - A/3 = %.5f%+.5fi   ->  c_1/c_0 = -gamma_1 = %.5f%+.5fi" % (g1.real, g1.imag, -g1.real, -g1.imag))
