"""Are the zeros of lambda_p or L_j concentrated at special points?  (README.md, section 3.2)

Python 3.10+, standard library only, assertions enabled.  Run in this directory:
    python -B points.py
For every prime 50 <= p <= 15,000 of the four tables and every c = a/b with |a| <= 12, 1 <= b <= 12,
the points are j = c (rational) and the roots of j^2 + j + c = 0 in F_p, restricted to 1 <= j <= p-2.
A point of F_p is a zero of a random polynomial with probability 1/p, so the expected number of hits
of a family is the sum of (number of points)/p.  The roots of j^2 + j + 1 are the primitive cube roots
of unity, present only for p = 1 mod 6.
"""
from fractions import Fraction as Fr
from math import isqrt
from pathlib import Path

if not __debug__:
    raise SystemExit('Do not disable assertions.')

HERE = Path(__file__).resolve().parent
FIN = HERE.parent
TABLES = [FIN/'sixth/spectrum.txt', FIN/'seventh/primes.txt', FIN/'eighth/primes.txt', HERE/'primes.txt']


def read():
    rows = {}
    for path in TABLES:
        for line in path.read_text().splitlines():
            if line.strip():
                a, b = line.split('|')
                p, g, d, h, *u = map(int, a.split())
                rows[p] = (set(u), set(map(int, b.split())))
    top = max(rows)
    assert sorted(rows) == [q for q in range(5, top + 1) if all(q % i for i in range(2, isqrt(q) + 1))]
    return rows


def sqrt_mod(a, p):
    """A square root of a modulo the odd prime p, or None (Tonelli-Shanks)."""
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1)//2, p) != 1:
        return None
    q, s = p - 1, 0
    while q % 2 == 0:
        q, s = q//2, s + 1
    z = 2
    while pow(z, (p - 1)//2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1)//2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2, i = t2*t2 % p, i + 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b*b % p, t*b*b % p, r*b % p
    assert r*r % p == a
    return r


def points(kind, c, p):
    if c.denominator % p == 0:
        return set()
    cm = c.numerator*pow(c.denominator, -1, p) % p
    if kind == 'rational':
        pts = {cm}
    else:
        r = sqrt_mod(1 - 4*cm, p)
        if r is None:
            return set()
        h = pow(2, -1, p)
        pts = {(-1 + r)*h % p, (-1 - r)*h % p}
    return {x for x in pts if 1 <= x <= p - 2}


def main():
    rows = read()
    ps = [p for p in rows if p >= 50]
    cs = sorted({Fr(a, b) for a in range(-12, 13) for b in range(1, 13)})
    print(f'{len(ps)} primes 50..{max(ps)}, {len(cs)} values of c')
    for kind in ('rational', 'quadratic'):
        for key, idx in (('W', 1), ('U', 0)):
            table = []
            tot = {1: [0, 0.0], 5: [0, 0.0]}
            for c in cs:
                hits, exp = 0, 0.0
                for p in ps:
                    pts = points(kind, c, p)
                    k = len(pts & rows[p][idx])
                    hits += k
                    exp += len(pts)/p
                    tot[p % 6][0] += k
                    tot[p % 6][1] += len(pts)/p
                table.append((hits, exp, c))
            table.sort(key=lambda t: (-t[0], t[1], t[2]))
            top = ', '.join(f'c={c}: {h} (expected {e:.2f})' for h, e, c in table[:3])
            cube = [t for t in table if t[2] == 1][0]
            print(f'{kind:9s} {key}_p: largest counts {top}')
            print(f'          all c together: p=1 mod 6 {tot[1][0]} hits (expected {tot[1][1]:.1f}), '
                  f'p=5 mod 6 {tot[5][0]} hits (expected {tot[5][1]:.1f})' +
                  (f'; c=1 (cube roots of unity): {cube[0]} (expected {cube[1]:.2f})' if kind == 'quadratic' else ''))


if __name__ == '__main__':
    main()
