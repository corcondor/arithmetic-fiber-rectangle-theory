"""Exact sign of L_m at single depths far beyond the table, to test predicted sign changes.

One depth costs O(m^2) integer operations by the adjoint formula (../resonance/adjoint.md)

    L_m = sum_{i=1}^m C(m-1,i-1) i^4 g_i Y_i,   Y_m = 1,
    Y_i = sum_{l=1}^{m-i} C(m-i-1,l-1) c(i,l) g_l Y_{i+l},   c(i,l) = 2i(4i^2 + 8il + 2l^2).

For each predicted change p (first index with the new sign, from predict.py) the script
evaluates L_m for m = p-w .. p+w and prints the signs and the place where the sign changes.
Usage:  python -B far.py 418 508 610 ...     (optional --w 2)
"""
import sys, time
from math import comb
try:
    from gmpy2 import mpz
except ImportError:
    mpz = int


def gs(n):
    g = [mpz(0), mpz(1)]
    for l in range(2, n + 1):
        s = mpz(0)
        row = 1                                      # C(l-2, i-1)
        for i in range(1, l):
            k = l - i
            s += row * g[i] * g[k] * (-2 * i * k - 4 * (i - k) ** 2)
            row = row * (l - 1 - i) // i
        g.append(l * s)
    return g


def L(m, g):
    Y = [mpz(0)] * (m + 2)
    Y[m] = mpz(1)
    for i in range(m - 1, 0, -1):
        n = m - i - 1
        s = mpz(0)
        row = 1                                      # C(n, l-1)
        for l in range(1, m - i + 1):
            s += row * (2 * i * (4 * i * i + 8 * i * l + 2 * l * l)) * g[l] * Y[i + l]
            row = row * (n - l + 1) // l
        Y[i] = s
    tot = mpz(0)
    row = 1
    for i in range(1, m + 1):
        tot += row * i ** 4 * g[i] * Y[i]
        row = row * (m - i) // i
    return tot


if __name__ == "__main__":
    args = sys.argv[1:]
    w = 2
    if "--w" in args:
        w = int(args[args.index("--w") + 1]); del args[args.index("--w"):args.index("--w") + 2]
    targets = [int(a) for a in args]
    t0 = time.time()
    g = gs(max(targets) + w)
    assert [int(L(m, g)) for m in range(1, 8)] == [1, -36, 1728, 144000, 35500032, 4090576896, -37650421776384]
    print("g_1..g_%d in %.0f s; L_1..L_7 reproduced" % (max(targets) + w, time.time() - t0), flush=True)
    for p in targets:
        t0 = time.time()
        signs = {}
        for m in range(p - w, p + w + 1):
            v = L(m, g)
            signs[m] = "0" if v == 0 else ("+" if v > 0 else "-")
        change = [m for m in range(p - w + 1, p + w + 1) if signs[m] != signs[m - 1]]
        print("predicted %d: %s  -> sign change at %s  (%.0f s)" % (p, " ".join("%d:%s" % kv for kv in sorted(signs.items())), change, time.time() - t0), flush=True)
