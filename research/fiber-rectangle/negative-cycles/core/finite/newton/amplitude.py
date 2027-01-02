"""Comparison of the exact sequence with the complete leading term suggested by ../oscillation.

../oscillation (31 Dec 2026) certifies a complex action q* = -kappa* + i omega* and proves, with
R_m = L_m/L_m(0), L_m(0) = 4^(m-1) prod_{i<m} 2(i+2)i^2, D_m = m^(3/4) exp(kappa* m^(1/3)) R_m, that
limsup D_m >= |b*| and liminf D_m <= -|b*|; under an unproved boundedness hypothesis the part of D_m
at frequency omega* is b* (so D_m would be 2 Re(b* exp(i omega* m^(1/3))) + o(1) if nothing else
contributes).  Here u*, v* = rho'(u*), q*, C* and b* = C*/(pi sqrt3 M(7/4)) are recomputed in the
variable of flow.py, using

    rho = 2 sqrt V,  u = 1/(2 sqrt x) - (1/4) int_0^x (V^(-1/2) - x^(-1/2)) dx/x,  Q = Theta,  rho'(u) = -4 theta V,

on the sheet reached clockwise (the mirror image of the one in flow.py, to match the path of
../oscillation), and D_m is compared with 2 Re(b* exp(i omega* m^(1/3))) for the exact L_m, m <= 330.
Usage:  python -B amplitude.py
"""
import numpy as np
import mpmath as mp
from scipy.integrate import solve_ivp
from scipy.special import gamma
from flow import coefficients, start, X0
from seq import load

a = 1


def rhs(tt, y, sa, sb):
    V, V1, V2, W, J, S, U = y          # W = V^(-1/3), S = V^(1/2) (continuous branches), J and U regularised integrals
    d = sb - sa
    s = sa + d * tt
    return [d * V1, d * V2, d * (4 * V1 * V2 - V1 + V) / (8 * V), -d * W * V1 / (3 * V), d * (np.exp(-s / 3) - W),
            d * S * V1 / (2 * V), -d * (1 / S - np.exp(-s / 2)) / 4]


def go(y, sa, sb):
    sol = solve_ivp(rhs, [0, 1], y, args=(sa, sb), rtol=1e-12, atol=1e-16, method="DOP853")
    assert sol.status == 0
    return sol.y[:, -1]


def quantities(y, s):
    V, V1, V2, W, J, S, U = y
    return 0.5 * np.exp(-s / 2) + U, 0.5 * (3 * np.exp(-s / 3) + J)        # u, Q


(V, V1, V2), _ = start(coefficients(a))
y = np.array([V, V1, V2, V ** (-1 / 3), -2 * X0 ** (2 / 3), V ** 0.5, -X0 ** 0.5], dtype=complex)
r, phi = 0.0115, -np.radians(302.0)
y = go(y, np.log(X0), np.log(r))
y = go(y, np.log(r), np.log(r) + 1j * phi)
s = np.log(r) + 1j * phi
for _ in range(30):
    ds = -0.6 * y[0] / y[1]
    y = go(y, s, s + ds)
    s += ds
V, V1, V2, W, J, S, U = y
u, Q = quantities(y, s)
# extrapolation to the zero: V ~ V1 (s - s*);  int V^(-1/2) ds = 2 sqrt(V)/V1,  int V^(-1/3) ds = (3/2) V^(2/3)/V1
u_star = u + S / (2 * V1)
q_star = Q + 0.75 * V * W / V1
v_star = -4 * V1
rho, rhop = 2 * S, -4 * V1
T = Q - q_star
w2 = 4 / W
B = (-rhop / rho - 2 * u * (1 - u * rho) + u * rhop ** 2 / rho ** 2) / (4 * rho)
C_star = T ** 1.75 * w2 * B
M = 3 ** 1.75 / (2 * np.pi * 3 ** 0.5) * gamma(0.75) ** 2 * gamma(1.25)
b_star = C_star / (np.pi * 3 ** 0.5 * M)
kap, om = -q_star.real, q_star.imag
print("u* = %.9f %+.9f i      (../oscillation: -4.12676114638 + 1.34707087480 i)" % (u_star.real, u_star.imag))
print("q* = %.9f %+.9f i      (../oscillation: -1.6080289004 + 6.2606584930 i)" % (q_star.real, q_star.imag))
print("rho'(u*) = %.8f %+.8f i, |arg T| = %.3f (must be < pi/3 = 1.047)" % (v_star.real, v_star.imag, abs(np.angle(T))))
print("|C*| = %.6f   (formula |u*| (4|rho'|)^(1/4) (3/4)^(7/4) = %.6f)" % (abs(C_star), abs(u_star) * (4 * abs(v_star)) ** 0.25 * 0.75 ** 1.75))
print("b* = %.6f %+.6f i,  |b*| = %.6f  (formula |u*||rho'|^(1/4)/(pi sqrt2 Gamma(3/4)) = %.6f),  arg b* = %.5f" % (
    b_star.real, b_star.imag, abs(b_star), abs(u_star) * abs(v_star) ** 0.25 / (np.pi * 2 ** 0.5 * gamma(0.75)), np.angle(b_star)))

L = load(330)["L"]
mp.mp.dps = 50
logL0 = mp.mpf(0)
print("\n    m      D_m (exact L_m)    2 Re(b* e^{i omega* m^(1/3)})    difference x m^(1/3)")
rows = []
for m in range(1, 331):
    if m > 1:
        i = m - 1
        logL0 += mp.log(4 * 2 * (i + 2) * i * i)
    lam = m ** (1 / 3.)
    D = float(mp.sign(L[m]) * mp.exp(mp.log(abs(L[m])) - logL0 + kap * lam)) * m ** 0.75
    P = 2 * (b_star * np.exp(1j * om * lam)).real
    rows.append((m, D, P))
    if m in (10, 20, 40, 60, 80, 100, 130, 160, 200, 240, 280, 300, 320, 330):
        print("%5d   % .6f          % .6f                   % .4f" % (m, D, P, (D - P) * lam))
for lo, hi in ((20, 80), (80, 160), (160, 240), (240, 330)):
    d = np.array([(D - P) for m, D, P in rows if lo < m <= hi])
    dd = np.array([D for m, D, P in rows if lo < m <= hi])
    print("m in (%d, %d]: max |D_m| = %.4f (2|b*| = %.4f), rms of D_m - prediction = %.4f" % (lo, hi, abs(dd).max(), 2 * abs(b_star), np.sqrt((d ** 2).mean())))

# sign changes of the leading term alone (no fitted number) and the fitted amplitude with kappa*, omega*, 3/4 fixed
pred = [(n * np.pi + np.pi / 2 - np.angle(b_star)) / om for n in range(0, 16)]
print("zeros of cos(omega* m^(1/3) + arg b*), as values of m:", ", ".join("%.1f" % (z ** 3) for z in pred if z > 1.2))
print("fit of D_m = Re[(c0 + c1/l + c2/l^2) e^{i omega* l}], l = m^(1/3), on lo <= m <= 330:")
for lo in (40, 80, 120, 180):
    ms = np.array([m for m, D, P in rows if m >= lo], dtype=float)
    lam = ms ** (1 / 3.)
    Dv = np.array([D for m, D, P in rows if m >= lo])
    A = np.array([np.cos(om * lam), -np.sin(om * lam), np.cos(om * lam) / lam, -np.sin(om * lam) / lam,
                  np.cos(om * lam) / lam ** 2, -np.sin(om * lam) / lam ** 2]).T
    coef, *_ = np.linalg.lstsq(A, Dv, rcond=None)
    c0 = complex(coef[0], coef[1])
    print("   lo = %3d: |c0| = %.4f (2|b*| = %.4f),  arg c0 = %.4f (arg b* = %.4f),  rms %.1e"
          % (lo, abs(c0), 2 * abs(b_star), np.angle(c0), np.angle(b_star), np.sqrt(np.mean((A @ coef - Dv) ** 2))))
