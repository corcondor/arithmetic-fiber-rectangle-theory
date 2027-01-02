"""Sign changes of L_r(a) for other exponents b and other members a of the family.

Prints the positions of the sign changes (linear interpolation of L_r / prod c_n) and the
spacing of their cube roots.  Usage: python universality.py R
"""
import sys
from fractions import Fraction
from math import comb


def run(R, a, b):
    def c(i, l):
        return 2 * i * (a * ((3 * i + 4 * l) * (i + l) + (b - 5) * l * (i + 2 * l)) + (i + 2 * l) * (i - l))
    g = [0, 1]
    for l in range(2, R + 1):
        g.append(l * sum(comb(l - 2, i - 1) * g[i] * g[l - i] * (-2 * a * i * (l - i) - (3 * a + 1) * (2 * i - l) ** 2)
                         for i in range(1, l)))
    h = [(p + 1) ** (b - 1) * g[p + 1] for p in range(R)]
    L = [h[0]]
    for n in range(1, R):
        nxt = []
        for p in range(R - n):
            s = h[p + 1]
            for j in range(p + 1):
                s += comb(p, j) * h[j] * g[p - j + 1] * c(n + j, p - j + 1)
            nxt.append(s)
        h = nxt
        L.append(h[0])
    x, prod = [], Fraction(1)
    for r in range(1, R + 1):
        if r > 1:
            prod *= c(r - 1, 1)
        x.append(Fraction(L[r - 1]) / prod)
    cross = [r + 1 + float(abs(x[r]) / (abs(x[r]) + abs(x[r + 1]))) for r in range(R - 1) if x[r] * x[r + 1] < 0]
    return L, cross


if __name__ == "__main__":
    R = int(sys.argv[1])
    for a, b in [(1, 5), (1, 7), (1, 9), (1, 3), (2, 5), (3, 5)]:
        L, cross = run(R, a, b)
        cube = [z ** (1 / 3) for z in cross]
        print("a = %d, b = %d: zeros among L_1..L_%d: %s" % (a, b, R, [r + 1 for r, v in enumerate(L) if v == 0]))
        print("   sign changes at", ", ".join("%.2f" % z for z in cross))
        print("   spacing of cube roots", ", ".join("%.4f" % (v - u) for u, v in zip(cube, cube[1:])), flush=True)
