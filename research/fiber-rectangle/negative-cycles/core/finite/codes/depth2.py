"""Depth 2 for all pairs (3, b): the leading coefficient equals -36 h_n(1,1,4),
h_n the complete homogeneous symmetric polynomial, n = (b-5)/2.
The equally spaced points 0,1,2 are the curve with j = 1728 (W = 0)."""
import sys, sympy as sp
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'fourth'))
from intervals import lie
t = sp.Symbol('t')
series = sp.series(1 / ((1 - t)**2 * (1 - 4*t)), t, 0, 40).removeO()
for n, b in enumerate(range(5, 81, 2)):
    lead = [v for r, v, _ in lie(2, b) if r == 2][0]
    hn = series.coeff(t, n)
    assert hn == (4**(n + 2) - 3*n - 7) // 9 and hn > 0
    assert lead == -36 * hn, (b, lead, hn)
    if b <= 15: print("b =", b, " L_2 =", lead, " = -36 *", hn)
u, v = sp.symbols('u v')
j = 256*(u**2 + u*v + v**2)**3 / (u*v*(u + v))**2
print("j at (u, v) = (1, 1):", j.subs({u: 1, v: 1}))
print("depth 2, b = 5..79: L_2 = -36 h_n(1,1,4) = -4 (4^(n+2) - 3n - 7), never zero")
print("OK")
