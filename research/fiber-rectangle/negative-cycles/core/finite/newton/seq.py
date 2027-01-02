"""Exact sequences for the Newton-series study of L_r (b = 5, the actual grid).

g_l, L_r from the integer recurrence (same as ../codes/signs.py),
a_r = L_r / prod_{n<r} c_n  with c_n = 4n(2n^2+4n+1),
y_k = sum_j C(k,j) (-1)^j a_{j+1}   (so that a_{n+1} = sum_k C(n,k) (-1)^k y_k).
Results are cached in seq_R.pickle next to this file.
"""
import os, pickle, sys
from fractions import Fraction
from math import comb


def integers(R, b=5):
    g = [0, 1]
    for l in range(2, R + 1):
        g.append(l * sum(comb(l - 2, i - 1) * g[i] * g[l - i] * (-2 * i * (l - i) - 4 * (2 * i - l) ** 2)
                         for i in range(1, l)))
    h = [(p + 1) ** (b - 1) * g[p + 1] for p in range(R)]
    L = [0, h[0]]
    for n in range(1, R):
        nxt = []
        for p in range(R - n):
            s = h[p + 1]
            for j in range(p + 1):
                i, l = n + j, p - j + 1
                s += comb(p, j) * h[j] * g[l] * 2 * i * ((3 * i + 4 * l) * (i + l) + (b - 5) * l * (i + 2 * l)
                                                           + (i + 2 * l) * (i - l))
            nxt.append(s)
        h = nxt
        L.append(h[0])
    return g, L


def load(R):
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "seq_%d.pickle" % R)
    if os.path.exists(path):
        return pickle.load(open(path, "rb"))
    g, L = integers(R)
    a, c = [None], Fraction(1)
    for r in range(1, R + 1):
        if r > 1:
            n = r - 1
            c *= 4 * n * (2 * n * n + 4 * n + 1)
        a.append(Fraction(L[r]) / c)
    y = [sum(comb(k, j) * (-1) ** j * a[j + 1] for j in range(k + 1)) for k in range(R)]
    out = {"g": g, "L": L, "a": a, "y": y}
    pickle.dump(out, open(path, "wb"))
    return out


if __name__ == "__main__":
    d = load(int(sys.argv[1]))
    print("terms:", len(d["L"]) - 1)
