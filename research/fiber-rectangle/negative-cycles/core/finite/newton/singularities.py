"""Zeros and poles of the trajectory rho(u) (rho'' = 2 rho (1 - u rho), formal branch at u = +infinity)
near the real axis, and the action q = Q(u) = int (4 rho)^(1/3) du at each of them.

rho is continued from the real axis: along the real axis to u = 0, up the imaginary axis, then along
horizontal lines.  Zeros and poles are found from the winding number of rho around grid cells
(+1 for a simple zero, -2 for a double pole) and refined.  The action is continued along the same
paths (from the right and from above), so every listed value is the one seen from the region
Re q large without passing around another singularity, as far as the grid resolves.
Usage:  python -B singularities.py
"""
import numpy as np
from scipy.integrate import solve_ivp
from flow import coefficients, start, X0

(V, V1, V2), _ = start(coefficients(1))
u0 = 1 / (2 * np.sqrt(X0)) - np.sqrt(X0)
q0 = 1.5 * X0 ** (-1 / 3) - X0 ** (2 / 3)


def rhs(t, y, ua, ub):
    r, rp, w, q = y
    d = ub - ua
    u = ua + d * t
    return [d * rp, d * 2 * r * (1 - u * r), d * w * rp / (3 * r), d * w]


def go(y, ua, ub, dense=False):
    s = solve_ivp(rhs, [0, 1], y, args=(ua, ub), rtol=1e-12, atol=1e-15, method="DOP853", dense_output=dense)
    return s


r0 = 2 * np.sqrt(V.real)
y = np.array([r0, -4 * V1.real, (4 * r0) ** (1 / 3), q0], dtype=complex)
y = go(y, u0, 0.0).y[:, -1]
print("rho(0) = %.10f, rho'(0) = %.10f, Q(0) = %.10f" % (y[0].real, y[1].real, y[3].real))

H, XL, XR, YT = 0.05, -9.0, 4.0, 6.0
ys = np.arange(1, int(YT / H) + 1) * H
xs = np.arange(int(XL / H), int(XR / H) + 1) * H
col = go(y, 0.0, 1j * YT, dense=True)
grid = np.zeros((len(ys), len(xs), 4), dtype=complex)
for k, yy in enumerate(ys):
    base = col.sol(yy / YT)
    left = go(base, 1j * yy, XL + 1j * yy, dense=True)
    right = go(base, 1j * yy, XR + 1j * yy, dense=True)
    for j, xx in enumerate(xs):
        grid[k, j] = left.sol(xx / XL) if xx < 0 else (right.sol(xx / XR) if xx > 0 else base)

rho = grid[:, :, 0]
found = []
for k in range(len(ys) - 1):
    for j in range(len(xs) - 1):
        c = [rho[k, j], rho[k, j + 1], rho[k + 1, j + 1], rho[k + 1, j]]
        wind = sum(np.angle(c[(i + 1) % 4] / c[i]) for i in range(4)) / (2 * np.pi)
        if abs(wind) > 0.5:
            found.append((int(round(wind)), k, j))
print("cells with nonzero winding:", len(found))
rows = []
for wind, k, j in found:
    ua = xs[j] + 1j * ys[k]
    st = grid[k, j]
    if wind > 0:                                      # simple zero: Newton on rho, carrying the state
        for _ in range(40):
            du = -0.7 * st[0] / st[1]
            st = go(st, ua, ua + du).y[:, -1]
            ua += du
            if abs(st[0]) < 1e-9:
                break
        uz = ua - st[0] / st[1]
        q = st[3] + 0.75 * st[2] * (uz - ua)
        rows.append(("zero", uz, q))
    else:                                             # double pole: Newton on v = rho^(-1/2)
        for _ in range(40):
            v, vp = st[0] ** -0.5, -0.5 * st[0] ** -1.5 * st[1]
            du = -0.7 * v / vp
            st = go(st, ua, ua + du).y[:, -1]
            ua += du
            if abs(st[0]) > 1e7:
                break
        v, vp = st[0] ** -0.5, -0.5 * st[0] ** -1.5 * st[1]
        up = ua - v / vp
        q = st[3] - 3 * st[2] * (ua - up)             # q - q_pole = 3 w (u - u_pole) near a double pole
        rows.append(("pole", up, q))
rows.sort(key=lambda r: -r[2].real)
print("kind    u                         q = Q(u)                  (first zero in ../oscillation: q* = -1.6080289 + 6.2606585 i)")
for kind, u, q in rows:
    print("%s   %9.5f %+9.5f i     %9.5f %+9.5f i" % (kind, u.real, u.imag, q.real, q.imag))
