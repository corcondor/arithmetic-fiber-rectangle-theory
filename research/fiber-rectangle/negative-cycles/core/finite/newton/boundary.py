"""Which ingredient makes a_m oscillate: the flow (u_j) or the boundary data (y0)?

a_m[f] = sum_j (-1)^(j-1) C(m-1,j-1) u_j^{(m)} f(j) for several boundary sequences f.
f = y0 is the actual one (a_m = L_m/Pi_m); the others are rational test sequences.
Usage:  python -B boundary.py M
"""
import sys
from fractions import Fraction as Fr
from math import comb
from seq import load
from eigen import left, cc

M = int(sys.argv[1])
g = load(330)["g"]
Pi = [None, Fr(1)]
for j in range(2, M + 1):
    Pi.append(Pi[-1] * cc(j - 1, 1))
tests = {
    "y0 (actual)": lambda j: Fr(j ** 4 * abs(g[j])) / Pi[j],
    "1/j": lambda j: Fr(1, j),
    "1/(j+1)^2": lambda j: Fr(1, (j + 1) ** 2),
    "1/(j^2+1)": lambda j: Fr(1, j * j + 1),
    "1/(j^2-3j/2+1)": lambda j: Fr(2, 2 * j * j - 3 * j + 2),
    "1/(j^2+9)": lambda j: Fr(1, j * j + 9),
}
vals = {k: [] for k in tests}
for m in range(1, M + 1):
    u = left(m, g)
    for k, f in tests.items():
        vals[k].append(float(sum((-1) ** (j - 1) * comb(m - 1, j - 1) * u[j] * f(j) for j in range(1, m + 1))))
for k, v in vals.items():
    ch = [m + 1 for m in range(1, M) if v[m - 1] * v[m] < 0]
    print("%-16s sign changes before m = %s" % (k, ch))
    print("   values at m = 20, 40, 80, %d: %s" % (M, ", ".join("%.3e" % v[m - 1] for m in (20, 40, 80, M) if m <= M)))
