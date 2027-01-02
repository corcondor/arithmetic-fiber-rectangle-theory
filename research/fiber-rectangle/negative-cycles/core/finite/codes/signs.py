"""Signs of L_r and of its two competing parts, for the actual grid (a = 1).

L_r = h_{r-1,1} + c_{r-1} L_{r-1},   c_n = 4n(2n^2+4n+1) + 2n(2n+... ) (b = 5: c_n = 4n(2n^2+4n+1)).
Usage: python signs.py R [b]
"""
import sys
from math import comb, log
from fractions import Fraction


def run(R, b=5):
    g = [0, 1]
    for l in range(2, R + 1):
        g.append(l * sum(comb(l - 2, i - 1) * g[i] * g[l - i] * (-2 * i * (l - i) - 4 * (2 * i - l) ** 2)
                         for i in range(1, l)))
    h = [(p + 1) ** (b - 1) * g[p + 1] for p in range(R)]
    out = [(1, h[0], None, None)]
    for n in range(1, R):
        nxt = []
        for p in range(R - n):
            s = h[p + 1]
            for j in range(p + 1):
                i, l = n + j, p - j + 1
                s += comb(p, j) * h[j] * g[l] * 2 * i * ((3 * i + 4 * l) * (i + l) + (b - 5) * l * (i + 2 * l)
                                                           + (i + 2 * l) * (i - l))
            nxt.append(s)
        out.append((n + 1, nxt[0], h[1], nxt[0] - h[1]))
        h = nxt
    return out


if __name__ == "__main__":
    R = int(sys.argv[1])
    b = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    rows = run(R, b)
    print("r  sign(L_r)  shift/product = -h_{r-1,1} / (c_{r-1} L_{r-1})   L_r/L_{r-1}")
    prev = None
    for r, L, shift, prod in rows:
        if shift is None:
            prev = L
            continue
        ratio = float(Fraction(-shift, prod)) if prod else float("nan")
        print(r, "+" if L > 0 else "-" if L < 0 else "0", "%.6f" % ratio, "%.4e" % float(Fraction(L, prev)))
        prev = L
    print("zeros among L_2..L_%d:" % R, [r for r, L, _, _ in rows if L == 0])
