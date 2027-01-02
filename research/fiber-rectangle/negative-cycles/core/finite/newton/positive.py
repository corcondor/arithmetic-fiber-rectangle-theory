"""The flow function V(x) on the positive real axis: monotone, no zero, V ~ A (log x)^4.
V is started by optimal truncation at x = 2e-4 (see flow.py) and continued by the ODE in s = log x.
Usage:  python -B positive.py
"""
import numpy as np
from scipy.integrate import solve_ivp
from flow import coefficients, start, X0

for a in (1, 2, 3):
    (V, V1, V2), _ = start(coefficients(a))

    def rhs(s, y):
        V, V1, V2 = y
        return [V1, V2, ((2 * a + 2) * V1 * V2 - V1 + V) / ((6 * a + 2) * V)]

    s1 = np.log(1e60)
    sol = solve_ivp(rhs, [np.log(X0), s1], [V.real, V1.real, V2.real], rtol=1e-12, atol=1e-18,
                    method="DOP853", dense_output=True)
    assert sol.status == 0
    grid = np.linspace(np.log(X0), s1, 20001)
    vals = sol.sol(grid)
    print("a = %d: V > 0 on the grid: %s, theta V > 0: %s, min theta V = %.3e, min theta^2 V = %.3e"
          % (a, bool((vals[0] > 0).all()), bool((vals[1] > 0).all()), vals[1].min(), vals[2].min()))
    print("   x, V(x), V/(log x)^4:", "; ".join("1e%d: %.4e, %.5f" % (e, sol.sol(np.log(10.0 ** e))[0],
          sol.sol(np.log(10.0 ** e))[0] / np.log(10.0 ** e) ** 4) for e in (2, 5, 10, 20, 40, 60)))
