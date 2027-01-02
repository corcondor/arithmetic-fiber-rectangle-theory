"""A toy recurrence that isolates the mechanism of the oscillation.

    z_1(m) = 1,     z_{n+1}(m) = z_n(m) - z_n(m-1) - eps (m-n-1) m^(-(e+1)) z_n(m-2),     a_r = (-1)^r z_r(r).

Without the last term this is the Pascal recurrence applied to a constant and a_r = 0 for r >= 2.
The last term has relative size m^(-e); for e = 2 it has the form of the l = 2 term of Theorem 2
(where eps = 1/2 to leading order).  The script prints where a_r changes sign and the spacing of
the sign changes in r^(1/(e+1)).
Usage: python toy.py R
"""
import sys
from fractions import Fraction

R = int(sys.argv[1])
for e, eps in [(2, Fraction(1, 2)), (2, Fraction(8)), (2, Fraction(64)), (1, Fraction(8)), (3, Fraction(64))]:
    z = {m: Fraction(1) for m in range(1, R + 1)}
    a = [Fraction(-1)]
    for n in range(1, R):
        z = {m: z[m] - z[m - 1] - (eps * (m - n - 1) / Fraction(m) ** (e + 1) * z[m - 2] if m - 2 >= n else 0)
             for m in range(n + 1, R + 1)}
        a.append((-1) ** (n + 1) * z[n + 1])
    cross = [r + 1 + float(abs(a[r]) / (abs(a[r]) + abs(a[r + 1]))) for r in range(2, R - 1) if a[r] * a[r + 1] < 0]
    print("e = %d, eps = %s: %d sign changes up to r = %d:" % (e, eps, len(cross), R), ", ".join("%.1f" % c for c in cross[:16]))
    for q in sorted({e + 1, 3}):
        roots = [c ** (1.0 / q) for c in cross]
        print("   spacing in r^(1/%d):" % q, ", ".join("%.3f" % (v - u) for u, v in zip(roots, roots[1:])), flush=True)
