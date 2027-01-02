"""Test of the prediction  a_m = L_m/Pi_m ~ m^k Re[(C0 + C1/v + C2/v^2) exp(Theta* v)],  v = m^(1/3),

with Theta* computed in flow.py from the flow function alone (no fitted frequency or decay rate).
For fixed (decay, frequency, k) the model is linear in the complex amplitudes; k is scanned.
Prints the relative rms error for the predicted constants and, for comparison, for the best
free pair found by a grid search, and the sign changes predicted by the fitted model.
Usage:  python -B predict.py
"""
import numpy as np
import mpmath as mp
from seq import load
from flow import constant

d = load(330)
mp.mp.dps = 40
N = np.arange(1, 331)
LOGA = np.array([float(mp.log(abs(mp.mpf(x.numerator) / mp.mpf(x.denominator)))) for x in d["a"][1:]])
SGN = np.array([1.0 if x > 0 else -1.0 for x in d["a"][1:]])


def fit(gamma, omega, lo, order=2):
    ns = N[lo - 1:]
    v = ns ** (1 / 3.)
    cols = []
    for k in range(order + 1):
        cols += [np.cos(omega * v) / v ** k, np.sin(omega * v) / v ** k]
    A = np.array(cols).T
    best = None
    for kappa in np.linspace(-4, 3, 281):
        target = SGN[lo - 1:] * np.exp(LOGA[lo - 1:] + gamma * v - kappa * np.log(ns))
        coef, *_ = np.linalg.lstsq(A, target, rcond=None)
        r = np.sqrt(np.mean((A @ coef - target) ** 2)) / np.hypot(coef[0], coef[1])
        if best is None or r < best[0]:
            best = (r, kappa, coef)
    return best


theta = constant(1, verbose=False)
g0, w0 = -theta.real, abs(theta.imag)
print("Theta* = %.5f %+.5f i" % (theta.real, theta.imag))
for lo in (60, 100, 180):
    r, kappa, coef = fit(g0, w0, lo)
    print("range m = %d..330, predicted constants: k = %.3f, relative rms %.2e" % (lo, kappa, r))
    best = None
    for gamma in np.linspace(1.2, 2.0, 33):
        for omega in np.linspace(6.20, 6.32, 49):
            rr, kk, _ = fit(gamma, omega, lo)
            if best is None or rr < best[0]:
                best = (rr, gamma, omega, kk)
    print("   best free pair on a grid: decay %.4f, frequency %.4f, k = %.3f, relative rms %.2e" % (best[1], best[2], best[3], best[0]))
# sign changes of the fitted model (fit on 100..330) continued to all m
r, kappa, coef = fit(g0, w0, 100)
def model(m):
    v = m ** (1 / 3.)
    return sum(coef[2 * k] * np.cos(w0 * v) / v ** k + coef[2 * k + 1] * np.sin(w0 * v) / v ** k for k in range(3))
ms = np.arange(2, 1201)
val = model(ms.astype(float))
pred = [int(m) + 1 for m, u, w in zip(ms, val, val[1:]) if u * w < 0]
act = [m for m in range(2, 331) if SGN[m - 2] * SGN[m - 1] < 0]
print("sign changes of L_m, first index with the new sign, m <= 330:", act)
print("sign changes of the model, m <= 1200:                       ", pred)
