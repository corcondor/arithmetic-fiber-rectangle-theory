"""Where L_r changes sign, and how fast its normalized size grows.

a_r = L_r / prod_{n<r} c_n,  c_n = 4n(2n^2+4n+1).  Sign changes are located by linear interpolation
of a_r between consecutive r.  Usage: python phase.py R
"""
import sys
from fractions import Fraction
from math import log
from signs import run

R = int(sys.argv[1])
rows = run(R)
a, c = [], Fraction(1)
for r, L, _, _ in rows:
    if r > 1:
        n = r - 1
        c *= 4 * n * (2 * n * n + 4 * n + 1)
    a.append((r, Fraction(L) / c))
cross = []
for (r0, x0), (r1, x1) in zip(a, a[1:]):
    if x0 * x1 < 0:
        cross.append(r0 + float(abs(x0) / (abs(x0) + abs(x1))))
print("zeros among L_1..L_%d:" % R, [r for r, x in a if x == 0])
print("k  crossing r_k  r_k^(1/3)  difference")
prev = None
for k, x in enumerate(cross):
    y = x ** (1 / 3)
    print(k, "%.3f" % x, "%.4f" % y, "" if prev is None else "%.4f" % (y - prev))
    prev = y
print("r  log|a_r| / r^(1/3)   (local maxima of |a_r| between crossings)")
for lo, hi in zip(cross, cross[1:]):
    seg = [(abs(x), r) for r, x in a if lo < r < hi]
    m, r = max(seg)
    print(r, "%.4f" % (log(float(m)) / r ** (1 / 3)), "%.4f" % log(float(m)))
