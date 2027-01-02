"""The entire function y(s) = sum_n C(s,n) (-1)^n a_{n+1}  (Newton series of the data y_k).

The series converges for every complex s because a_n decays faster than any power.
Prints y at negative real s with the size of the last terms used (a crude error bar).
Usage: python continuation.py R
"""
import sys
import mpmath as mp
from seq import load

R = int(sys.argv[1])
d = load(R)
mp.mp.dps = 50
a = [None] + [mp.mpf(x.numerator) / mp.mpf(x.denominator) for x in d["a"][1:]]


def y(s):
    term, tot, tail = mp.mpf(1), mp.mpf(0), []
    for n in range(R - 1):
        t = term * a[n + 1]
        tot += t
        tail.append(abs(t))
        term *= (n - s) / (n + 1)
    return tot, max(tail[-20:])


print("exact small values: y_0 .. y_4 =", [str(v) for v in d["y"][:5]])
print("y(2) from the series:", mp.nstr(y(mp.mpf(2))[0], 15), " exact:", mp.nstr(mp.mpf(d["y"][2].numerator) / d["y"][2].denominator, 15))
print("sigma   y(-sigma)   size of last terms")
prev = None
for i in range(1, 51):
    sg = mp.mpf(i) / 20
    v, err = y(-sg)
    mark = "  <-- sign change" if prev is not None and prev * v < 0 else ""
    if i % 5 == 0 or mark:
        print(mp.nstr(sg, 3), mp.nstr(v, 10), mp.nstr(err, 2), mark)
    prev = v
