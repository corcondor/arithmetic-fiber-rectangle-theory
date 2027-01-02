"""Blind test of the predicted sign change: the model of predict.py (fitted on m <= 330) puts the
next sign change of L_m at m = 339 (L_338 and L_339 of opposite sign).  This script computes the
exact integers up to R and prints the signs from 325 on.   Usage:  python -B blind.py 345
"""
import sys, time
from seq import integers

R = int(sys.argv[1])
t = time.time()
g, L = integers(R)
print("computed L_1..L_%d in %.0f s" % (R, time.time() - t))
print("signs:", " ".join("%d:%s" % (m, "+" if L[m] > 0 else "-" if L[m] < 0 else "0") for m in range(325, R + 1)))
print("sign changes (first index with the new sign) for 300 < m <= %d:" % R, [m for m in range(301, R + 1) if L[m - 1] * L[m] < 0])
