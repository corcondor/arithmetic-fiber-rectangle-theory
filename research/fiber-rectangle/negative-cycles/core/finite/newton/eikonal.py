"""Check of the eikonal rule for the left eigenvector:  u_{j+1}/u_j ~ 1/G(x_j),  where x_j > 0 solves
V(x_j) = zeta_j, G = V/x, and zeta_j = (m-j-1) c(j,2)/(c_j c_{j+1})  (= m/(8 j^3) to leading order).
Also checks 0 < u_1 < u_2 < ... <= 1 for every m up to M.
Usage:  python -B eikonal.py M
"""
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from seq import load
from eigen import left, cc
from flow import coefficients, start, X0

g = load(330)["g"]
M = int(sys.argv[1])
ok = True
for m in range(2, M + 1):
    u = left(m, g)
    ok &= all(0 < u[j] <= u[j + 1] <= 1 for j in range(1, m))
print("0 < u_1 <= u_2 <= ... <= u_m = 1 for all 2 <= m <= %d: %s" % (M, ok))

(V, V1, V2), _ = start(coefficients(1))
sol = solve_ivp(lambda s, y: [y[1], y[2], (4 * y[1] * y[2] - y[1] + y[0]) / (8 * y[0])], [np.log(X0), np.log(1e4)],
                [V.real, V1.real, V2.real], rtol=1e-12, atol=1e-16, dense_output=True, method="DOP853")
Vof = lambda s: sol.sol(s)[0]
for m in (200, 330):
    u = left(m, g)
    print("m = %d, u_1 = %.4e, log(u_1)/m^(1/3) = %.4f" % (m, float(u[1]), np.log(float(u[1])) / m ** (1 / 3.)))
    print("    j    u_{j+1}/u_j   1/G(x_j)    zeta_j     m/(8j^3)")
    for j in (3, 5, 8, 12, 20, 30):
        zeta = (m - j - 1) * cc(j, 2) / (cc(j, 1) * cc(j + 1, 1))
        s = brentq(lambda s: Vof(s) - zeta, np.log(X0), np.log(1e4))
        print("  %3d    %.6f     %.6f    %.5f    %.5f" % (j, float(u[j + 1] / u[j]), np.exp(s) / zeta, zeta, m / (8 * j ** 3)))
