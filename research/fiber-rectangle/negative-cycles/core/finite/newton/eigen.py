"""Left eigenvector of the triangular operator behind L_m, in the Pascal gauge.

With q_l(j) = |g_l| c(j,l)/(l-1)!, c(i,l) = 2i(4i^2+8il+2l^2), c_j = c(j,1), the
numbers u_j = u_j^{(m)} (1 <= j <= m) are defined by u_m = 1 and

    u_j = sum_{l=1}^{m-j} (-1)^(l-1) q_l(j)/(c_j ... c_{j+l-1}) (m-j-1)_(l-1) u_{j+l},

where (x)_(k) is the falling factorial.  Then (exact identity, checked below)

    a_m = L_m / Pi_m = sum_j (-1)^(j-1) C(m-1,j-1) u_j y0_{j-1},   y0_{j-1} = j^4 |g_j| / Pi_j.

Usage:  python -B eigen.py M1 M2 ...   (prints u_j for each m)
"""
import sys
from fractions import Fraction
from math import comb, factorial
from seq import load


def cc(i, l):
    return 2 * i * (4 * i * i + 8 * i * l + 2 * l * l)


def left(m, g):
    u = [None] * (m + 2)
    u[m] = Fraction(1)
    for j in range(m - 1, 0, -1):
        s, den, ff = Fraction(0), 1, 1
        for l in range(1, m - j + 1):
            den *= cc(j + l - 1, 1)
            if l > 1:
                ff *= (m - j - l + 1)
            s += (-1) ** (l - 1) * Fraction(abs(g[l]) * cc(j, l) * ff, factorial(l - 1) * den) * u[j + l]
        u[j] = s
    return u


if __name__ == "__main__":
    d = load(330)
    g, a = d["g"], d["a"]
    for m in map(int, sys.argv[1:]):
        u = left(m, g)
        Pi, tot = Fraction(1), Fraction(0)
        for j in range(1, m + 1):
            if j > 1:
                Pi *= cc(j - 1, 1)
            tot += (-1) ** (j - 1) * comb(m - 1, j - 1) * u[j] * j ** 4 * abs(g[j]) / Pi
        print("m = %d: identity a_m = sum_j ... holds: %s" % (m, tot == a[m]))
        print("  j, u_j:")
        for j in range(1, m + 1):
            if j <= 40 or j % 10 == 0:
                print("  %4d  % .6e" % (j, float(u[j])))
