"""Fit of the correction terms to exact values of R_m (samples.txt) and comparison with theory.

D_m = m^(3/4) exp(kappa* lambda) R_m,  lambda = m^(1/3).  Theory (../oscillation for b*, correction.py for gamma_1):
    D_m = Re[ 2 b* exp(i omega* lambda - gamma_1/lambda) (1 + d_{3/2} lambda^(-3/2) + d_2 lambda^(-2) + ...) ].
Usage:  python -B fitcorr.py
"""
import numpy as np
import mpmath as mp

mp.mp.dps = 40
KAP, OM = 1.6080289004, 6.2606584930
B = complex(-0.114052, 0.492214)
G1 = complex(-2.4482, -0.8353)

rows = []
for f in ("samples.txt",):
    for line in open(f):
        p = line.split()
        if len(p) == 2:
            m = int(p[0]); lam = m ** (1 / 3)
            rows.append((m, lam, float(mp.mpf(p[1]) * mp.exp(KAP * lam)) * m ** 0.75))
rows.sort()
M = np.array([r[0] for r in rows]); LAM = np.array([r[1] for r in rows]); D = np.array([r[2] for r in rows])
print("%d exact values, m = %d .. %d" % (len(M), M[0], M[-1]))


def fit(lo, powers, fixed=None):
    sel = LAM >= lo
    lam, d = LAM[sel], D[sel]
    e = np.exp(1j * OM * lam)
    if fixed is not None:
        e = e * fixed(lam)
    cols = []
    for p in powers:
        cols += [(e * lam ** -p).real, -(e * lam ** -p).imag]
    A = np.array(cols).T
    coef, *_ = np.linalg.lstsq(A, d, rcond=None)
    c = coef[0::2] + 1j * coef[1::2]
    return c, np.sqrt(np.mean((A @ coef - d) ** 2))


print("1. free fit  D = Re[e^{i omega lam} sum_p c_p lam^-p];  theory: c_0 = 2b* = %.4f%+.4fi, c_1/c_0 = -gamma_1 = %.3f%+.3fi" % (2 * B.real, 2 * B.imag, -G1.real, -G1.imag))
for powers in ((0, 1, 2), (0, 1, 1.5, 2), (0, 1, 1.5, 2, 2.5), (0, 1, 1.5, 2, 2.25, 2.5, 3)):
    for lo in (4.0, 5.0, 6.0):
        c, rms = fit(lo, powers)
        print("   powers %-28s lam >= %.0f: c_0 = %.4f%+.4fi (|c_0| %.4f, arg %.4f), c_1/c_0 = %.3f%+.3fi, rms %.1e"
              % (powers, lo, c[0].real, c[0].imag, abs(c[0]), np.angle(c[0]), (c[1] / c[0]).real, (c[1] / c[0]).imag, rms))
print("2. leading term and first correction fixed by theory:  D = Re[2b* e^{i omega lam - gamma_1/lam} (1 + sum_p d_p lam^-p)]")
fx = lambda lam: 2 * B * np.exp(-G1 / lam)
for powers in ((1.5,), (1.5, 2), (1.5, 2, 2.5), (1.5, 2, 2.25, 2.5, 3)):
    for lo in (4.0, 5.0, 6.0):
        c, rms = fit(lo, powers, fixed=None)  # placeholder to keep the interface simple
        sel = LAM >= lo
        lam, d = LAM[sel], D[sel]
        e = np.exp(1j * OM * lam) * fx(lam)
        cols = []
        for p in powers:
            cols += [(e * lam ** -p).real, -(e * lam ** -p).imag]
        A = np.array(cols).T
        coef, *_ = np.linalg.lstsq(A, d - e.real, rcond=None)
        dd = coef[0::2] + 1j * coef[1::2]
        rms = np.sqrt(np.mean((A @ coef - (d - e.real)) ** 2))
        print("   powers %-22s lam >= %.0f: d_1.5 = %.3f%+.3fi (|d| %.3f)%s, rms %.1e" % (powers, lo, dd[0].real, dd[0].imag, abs(dd[0]),
              ", d_2 = %.2f%+.2fi" % (dd[1].real, dd[1].imag) if len(dd) > 1 else "", rms))
sel = LAM >= 4
e0 = (2 * B * np.exp(1j * OM * LAM)).real
e1 = (2 * B * np.exp(1j * OM * LAM - G1 / LAM)).real
for lo, hi in ((3, 5), (5, 7), (7, 9), (9, 11)):
    s = (LAM >= lo) & (LAM < hi)
    if s.any():
        print("lam in [%d, %d): rms of D - leading = %.4f;  rms of D - (leading with gamma_1) = %.4f;  the latter times lam^1.5 = %.3f"
              % (lo, hi, np.sqrt(np.mean((D[s] - e0[s]) ** 2)), np.sqrt(np.mean((D[s] - e1[s]) ** 2)), np.sqrt(np.mean(((D[s] - e1[s]) * LAM[s] ** 1.5) ** 2))))
