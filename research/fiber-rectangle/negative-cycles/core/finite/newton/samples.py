"""Exact values of R_m = L_m / L_m(0) at depths spread evenly in m^(1/3), for fitting the correction terms.
L_m(0) = 8^(m-1) ((m-1)!)^2 (m+1)! / 2  (../oscillation, ../sixteenth/norms.md).
Each depth is one O(m^2) evaluation (far.py).  Output: m, R_m to 30 digits.
Usage:  python -B samples.py 2.0 10.6 0.06 > samples.txt   (about 40 minutes with gmpy2)
"""
import sys
import mpmath as mp
from far import gs, L

mp.mp.dps = 40
lo, hi, step = (float(a) for a in sys.argv[1:4])
ms, lam = [], lo
while lam <= hi + 1e-9:
    m = int(round(lam ** 3))
    if not ms or m != ms[-1]:
        ms.append(m)
    lam += step
g = gs(max(ms))
for m in ms:
    v = int(L(m, g))
    logL0 = (m - 1) * mp.log(8) + 2 * mp.loggamma(m) + mp.loggamma(m + 2) - mp.log(2)
    R = mp.sign(v) * mp.exp(mp.log(abs(v)) - logL0)
    print(m, mp.nstr(R, 30), flush=True)
