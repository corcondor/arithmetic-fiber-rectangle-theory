"""Sign changes predicted by the asymptotic formula, with and without fitted terms, and their sensitivity.

(a) theory only:   D_m = Re[2 b* exp(i omega* lam - gamma_1/lam)]            (no number taken from the integers L_m)
(b) theory + fit:  the same times (1 + d_{3/2} lam^(-3/2) + d_2 lam^(-2)),   d from fitcorr.py (lam >= 5)
Prints the first index with the new sign for each crossing and the distance of the crossing from the nearest integer
boundary, i.e. how large an error in the position would change the predicted index.
Usage:  python -B horizon.py [upper limit of m, default 12000]
"""
import sys
import numpy as np
from scipy.optimize import brentq

OM = 6.2606584930
B = complex(-0.114052, 0.492214)
G1 = complex(-2.4482, -0.8353)
D15, D2 = complex(0.117, -0.033), complex(-0.40, 0.65)
KNOWN = [3, 7, 14, 25, 41, 62, 88, 122, 163, 212, 271, 339, 418, 508, 610, 725, 853, 996, 1154]


def model(lam, fitted):
    z = 2 * B * np.exp(1j * OM * lam - G1 / lam)
    if fitted:
        z = z * (1 + D15 * lam ** -1.5 + D2 * lam ** -2)
    return z.real


def crossings(limit, fitted):
    out, grid = [], np.linspace(1.3, limit ** (1 / 3), 40000)
    v = model(grid, fitted)
    for i in np.where(v[1:] * v[:-1] < 0)[0]:
        out.append(brentq(model, grid[i], grid[i + 1], args=(fitted,)) ** 3)
    return out


limit = int(sys.argv[1]) if len(sys.argv) > 1 else 12000
for fitted in (False, True):
    xs = crossings(limit, fitted)
    idx = [int(np.floor(x)) + 1 for x in xs]
    n = min(len(KNOWN), len(idx))
    hits = sum(1 for a, b in zip(idx, KNOWN) if a == b)
    print("%s: %d of the %d known sign changes (3 .. 1154) reproduced; misses: %s" % ("theory + fit" if fitted else "theory only ", hits, n,
          [(k, a) for a, k in zip(idx, KNOWN) if a != k]))
    if fitted:
        print("predicted sign changes beyond 1154 (first index with the new sign; in brackets the crossing position):")
        print("  " + ", ".join("%d [%.2f]" % (i, x) for i, x in zip(idx, xs) if i > 1154))
        margins = [min(x - np.floor(x), np.ceil(x) - x) for x in xs]
        print("crossings nearer than 0.1 to an integer (most sensitive):", ", ".join("%.2f" % x for x, mg in zip(xs, margins) if mg < 0.1 and x > 300))
    else:
        theory = xs
print("difference between (a) and (b) in the crossing position:", ", ".join("%.0f: %+.2f" % (b, a - b) for a, b in zip(theory, xs) if b > 20)[:900])
