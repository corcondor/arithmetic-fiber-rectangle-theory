"""Exact quadratic-field tests for the triangular ODE, Python 3.10+.

Original questions by Yuta Shibahara (corcondor).
Joint research by Yuta Shibahara and AI. Use gmpy2 for speed.
"""

from math import factorial, lcm
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import spectrum as sp  # noqa: E402

try:
    from gmpy2 import mpz, gcd
except ImportError:
    from math import gcd

    mpz = int
if not __debug__:
    raise RuntimeError("Run the certificate without -O")


def truncations(M):
    """Yield the first floor((m-1)/2)+4 coefficients, m odd.
    Retain a triangular set d+k<=D.  All entries are unsigned.
    """
    assert M >= 5 and M % 2
    D = (M - 1) // 2 + 3
    _, B, K = sp.jet(D + 1)
    B = list(map(mpz, map(abs, B)))
    K = list(map(mpz, map(abs, K)))
    a = [[B[d + 1]] for d in range(D + 1)]
    for r in range(1, M):
        new = []
        for d in range(min(M - r - 1, D) + 1):
            cols = min(r, D - d) + 1
            y = [mpz(0)] + ([(d + 1) * v for v in a[d + 1]] if cols > 1 else [])
            assert len(y) == cols
            for i in range(d + 1):
                c = 2 * (r + d + 2) * (r + i) ** 2 * K[d - i + 1]
                for k, v in enumerate(a[i][:cols]):
                    y[k] += c * v
            new.append(y)
        a = new
        m = r + 1
        if m % 2 == 1:
            t = [u * (4**r) * (-1) ** k for k, u in enumerate(a[0][: (m - 1) // 2 + 4])]
            assert t[0] == 8**r * factorial(r) ** 2 * factorial(m + 1) // 2
            yield m, t


def root_test(m, p):
    # Scale the input by an integral common column denominator
    # and an extra 4. The square root then has integral coefficients.
    s = mpz(4 * lcm(*(2 * j * j * (j + 1) for j in range(1, m))))
    f = s
    a = [mpz(1)]
    d = (m - 1) // 2
    for k in range(1, d + 4):
        num = p[k] * f if k < m else mpz(0)
        z, rem = divmod(num, p[0])
        assert rem == 0
        z -= 2 * sum((a[i] * a[k - i] for i in range(1, (k + 1) // 2)), mpz(0))
        if k % 2 == 0:
            z -= a[k // 2] ** 2
        assert z % 2 == 0
        a.append(z // 2)
        f *= s
        if k == d + 2:
            v = gcd(a[-1], a[-2])
            if v == 0:
                return (0, 0, None)
            while True:
                e = gcd(v, s)
                if e == 1:
                    break
                v //= e
            if v == 1:
                return (1, 1, None)
    return v, gcd(v, a[-1]), a[-1] * pow(int(s), -(d + 3), int(v)) % v


def main():
    rounds = 0
    short = sp.direct(25)[0]
    for m, t in truncations(223):
        if m <= 25:
            assert t == short[m][: len(t)]
        if m < 5:
            continue
        rounds += 1
        x, y, w = root_test(m, t)
        if x != 1:
            print("Two-term survivor", m, int(x), "third residue", int(w))
        assert (x, y, w) == (1237, 1, 506) if m == 191 else (x, y, w) == (1, 1, None)
    print("Three coefficients clear all", rounds, "orders")
    # For quadratic fields ramifying only at 2,3,11 the positive squarefree radicands divide 66.
    left = []
    for m in range(5, 224, 2):
        for d in [2, 3, 6, 11, 22, 33, 66]:
            if m < 11 and d % 11 == 0:
                continue
            if all(pow(d, (q - 1) // 2, q) == 1 for q in (5, 7, 13) if q <= m):
                left.append((m, d))
    assert left == [(5, 6), (11, 11)]
    for m, d, q, t in ((5, 6, 13, 4), (11, 11, 29, 3)):
        assert pow(d, (q - 1) // 2, q) == q - 1
        f = short[m]
        assert sum(v * t**j for j, v in enumerate(f)) % q == 0
        assert sum(j * v * t ** (j - 1) for j, v in enumerate(f) if j) % q != 0
        print("radicand", d, "order", m, "inert prime", q, "simple root", t)


if __name__ == "__main__":
    main()
