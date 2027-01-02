"""L_m as an alternating sum over chains  M_0 < M_1 < ... < M_k = m  with positive weights:

    (-1)^(m-1) L_m = sum_k (-1)^k W_{m,k},
    W_{m,k} = sum over chains of  M_0^4 |g_{M_0}| * prod_{i=1..k} w(M_{i-1}, M_i) / (m - M_{i-1}),
    w(M', M) = (M-1) C(M-2, l-1) |g_l| c(M', l),  l = M - M',  c(i,l) = 2i(4i^2 + 8il + 2l^2).

Checks the formula against the integer recurrence and prints the sizes of W_{m,k}.
Usage: python chains.py M
"""
import sys
from fractions import Fraction
from math import comb
from seq import integers

M = int(sys.argv[1])
g, L = integers(M)


def w(Mp, Mq):
    l = Mq - Mp
    return (Mq - 1) * comb(Mq - 2, l - 1) * abs(g[l]) * 2 * Mp * (4 * Mp * Mp + 8 * Mp * l + 2 * l * l)


ok = True
for m in range(1, M + 1):
    F = {Mq: Fraction(Mq ** 4 * abs(g[Mq])) for Mq in range(1, m + 1)}
    W = [F[m]]
    for k in range(1, m):
        F = {Mq: sum(F[Mp] * w(Mp, Mq) / (m - Mp) for Mp in range(1, Mq) if Mp in F) for Mq in range(k + 1, m + 1)}
        W.append(F[m])
    total = sum((-1) ** k * x for k, x in enumerate(W))
    ok &= (total == (-1) ** (m - 1) * L[m])
    if m in (2, 3, 4, 5, 8, 12, M):
        big = max(W)
        print("m =", m, " L_m =", L[m] if m <= 8 else "%.3e" % L[m], " max_k W_{m,k} / |L_m| = %.3e" % float(big / abs(L[m])),
              " at k =", W.index(big))
        if m <= 5:
            print("    W_{m,k} =", [str(x) for x in W])
print("alternating chain formula equals L_m for all m <= %d:" % M, ok)
