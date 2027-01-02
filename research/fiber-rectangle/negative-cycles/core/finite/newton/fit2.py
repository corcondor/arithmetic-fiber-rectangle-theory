"""Constrained fits of a_n ~ n^kappa exp(-gamma v) [cos, sin](omega v) (1 + ./v + ./v^2), v = n^(1/3).
For fixed (gamma, omega, kappa) the model is linear in the amplitudes."""
import numpy as np, mpmath as mp
from seq import load

d = load(330)
mp.mp.dps = 40
N = np.arange(1, 331)
LOGA = np.array([float(mp.log(abs(mp.mpf(x.numerator) / mp.mpf(x.denominator)))) for x in d["a"][1:]])
SGN = np.array([1.0 if x > 0 else -1.0 for x in d["a"][1:]])


def rms(gamma, omega, lo, order=2):
    ns = N[lo - 1:]
    v = ns ** (1 / 3.)
    cols = []
    for k in range(order + 1):
        cols += [np.cos(omega * v) / v ** k, np.sin(omega * v) / v ** k]
    A = np.array(cols).T
    best = None
    for kappa in np.linspace(-4, 3, 141):
        target = SGN[lo - 1:] * np.exp(LOGA[lo - 1:] + gamma * v - kappa * np.log(ns))
        coef, *_ = np.linalg.lstsq(A, target, rcond=None)
        r = np.sqrt(np.mean((A @ coef - target) ** 2)) / np.hypot(coef[0], coef[1])
        if best is None or r < best[0]:
            best = (r, kappa)
    return best


beta = 2 ** -0.5
mod = 3 * np.pi ** (2 / 3.)
cands = [
    ("cube roots of unity with omega = 2 pi", 2 * np.pi / 3 ** 0.5, 2 * np.pi),
    ("zeta(2s) law (|c| = 3 pi^(2/3), angle 60 degrees)", mod * 0.5, mod * 3 ** 0.5 / 2),
    ("|c| = 3 pi^(2/3), omega = 2 pi", (mod ** 2 - 4 * np.pi ** 2) ** 0.5, 2 * np.pi),
    ("gamma = 3/2, omega = 2 pi", 1.5, 2 * np.pi),
]
for lo in (100, 180):
    print("fit range n = %d..330" % lo)
    best = None
    for gamma in np.linspace(0.8, 2.2, 57):
        for omega in np.linspace(6.15, 6.35, 81):
            r, kappa = rms(gamma, omega, lo)
            if best is None or r < best[0]:
                best = (r, gamma, omega, kappa)
    print("  %-52s gamma %.4f omega %.5f kappa %.3f  relative rms %.2e" % ("free (grid search)", best[1], best[2], best[3], best[0]))
    for name, g0, w0 in cands:
        r, kappa = rms(g0, w0, lo)
        print("  %-52s gamma %.4f omega %.5f kappa %.3f  relative rms %.2e" % (name, g0, w0, kappa, r))
y = d["y"]
print("y_k > 0 for all k < 330:", all(v > 0 for v in y), "  increasing:", all(u < v for u, v in zip(y, y[1:])))
print("y_k / k^1.5 at k = 50, 100, 200, 329:", ["%.5f" % (float(y[k]) / k ** 1.5) for k in (50, 100, 200, 329)])
