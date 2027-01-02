"""Check of the dispersion relation  |g_j|/(j-1)! = (1/2 pi) int_0^inf D(t) t^(-j-1) dt,
D(t) = 2 |Im V(-t + i0)|, i.e. that the Borel sum of V is analytic in the plane cut along
the negative axis, with no other singularity on the first sheet.
V(-t + i0) is obtained from the ODE: along x > 0 to radius r0, a half turn, then along the cut.
Usage:  python -B dispersion.py
"""
from math import factorial
import numpy as np
from scipy.integrate import solve_ivp, quad
from flow import coefficients, start, X0

a = 1
g = coefficients(a)
(V, V1, V2), _ = start(g)


def rhs(tt, y, d):
    V, V1, V2 = y
    return [d * V1, d * V2, d * ((2 * a + 2) * V1 * V2 - V1 + V) / ((6 * a + 2) * V)]


r0 = 0.02
kw = dict(rtol=1e-12, atol=1e-18, method="DOP853")
y = solve_ivp(rhs, [np.log(X0), np.log(r0)], [V, V1, V2], args=(1.0,), **kw).y[:, -1]
y = solve_ivp(rhs, [0, np.pi], y, args=(1j,), **kw).y[:, -1]
out = solve_ivp(rhs, [np.log(r0), np.log(1e40)], y, args=(1.0,), dense_output=True, **kw)
inn = solve_ivp(rhs, [np.log(r0), np.log(1.5e-3)], y, args=(1.0,), dense_output=True, **kw)


def D(s):
    v = out.sol(s)[0] if s >= np.log(r0) else inn.sol(s)[0]
    return 2 * abs(v.imag)


print("D(t) = 2|Im V(-t+i0)|:", ", ".join("t=%g: %.4e" % (t, D(np.log(t))) for t in (0.002, 0.005, 0.02, 0.1, 1, 100, 1e6)))
print("sign of Im V(-t+i0) constant on the grid:", len({np.sign((out.sol(s)[0]).imag) for s in np.linspace(np.log(r0), np.log(1e40), 400)}) == 1)
for j in range(1, 9):
    f = lambda s: D(s) * np.exp(-j * s)
    val = 0.0
    edges = [np.log(1.5e-3), np.log(0.01), np.log(0.05), 0.0, 5.0, 20.0, 50.0, np.log(1e40)]
    for lo, hi in zip(edges, edges[1:]):
        val += quad(f, lo, hi, limit=300, epsabs=0, epsrel=1e-10)[0]
    exact = abs(g[j]) / factorial(j - 1)
    print("j = %d: integral / (2 pi) = %.8f, |g_j|/(j-1)! = %d, ratio %.8f" % (j, val / (2 * np.pi), exact, val / (2 * np.pi) / exact))
