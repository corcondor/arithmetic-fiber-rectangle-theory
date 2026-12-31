"""Elementary certificates for periodic sequences over small prime fields.

Original questions by Yuta Shibahara (corcondor). Joint work with AI.
Only the Python standard library is needed for the light checks.
"""

from array import array
from math import gcd, isqrt, lcm, prod
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError('Assertions required')
assert array('I').itemsize == 4


# Lucas certificates. Each row contains a generator and all distinct
# prime divisors of q-1. Roots below 1001 are checked by trial division.
WITNESSES = {
    2251: (7, [2, 3, 5]),
    7549: (2, [2, 3, 17, 37]),
    353641: (11, [2, 3, 5, 7, 421]),
    732541: (10, [2, 3, 5, 29, 421]),
    1386659: (2, [2, 7, 13, 19, 401]),
    47279: (7, [2, 7, 11, 307]),
    1097: (3, [2, 137]),
    54851: (6, [2, 5, 1097]),
    42597286601: (3, [2, 5, 11, 353, 54851]),
    157193380600163813309: (2, [2, 13, 19, 79, 47279, 42597286601]),
    3079: (6, [2, 3, 19]),
    3637: (2, [2, 3, 101]),
    4111: (12, [2, 3, 5, 137]),
    4951: (6, [2, 3, 5, 11]),
    6211: (2, [2, 3, 5, 23]),
    9001: (7, [2, 3, 5]),
    11831: (7, [2, 5, 7, 13]),
    17351: (11, [2, 5, 347]),
    4519: (3, [2, 3, 251]),
    81343: (6, [2, 3, 4519]),
    110969: (6, [2, 11, 13, 97]),
    579281: (11, [2, 5, 13, 557]),
    3500201: (3, [2, 5, 11, 37, 43]),
    5563013: (2, [2, 7, 13, 17, 29, 31]),
    13277801: (3, [2, 5, 197, 337]),
    2707: (2, [2, 3, 11, 41]),
    9745201: (13, [2, 3, 5, 2707]),
    3021012311: (7, [2, 5, 31, 9745201]),
    9461: (3, [2, 5, 11, 43]),
    75689: (3, [2, 9461]),
    11795676517: (2, [2, 3, 13, 37, 75689]),
    58543: (6, [2, 3, 11, 887]),
    43438907: (2, [2, 7, 53, 58543]),
    12857916473: (3, [2, 37, 43438907]),
    17615988547: (5, [2, 3, 13, 137, 401, 4111]),
    77659: (2, [2, 3, 7, 43]),
    11416525335601: (29, [2, 3, 5, 7, 11, 37, 43, 77659]),
    2609: (3, [2, 163]),
    1377553: (5, [2, 3, 11, 2609]),
    75702047563: (2, [2, 3, 43, 71, 1377553]),
    302808190253: (2, [2, 75702047563]),
    1097982497857379: (2, [2, 7, 37, 302808190253]),
    1811: (6, [2, 5, 181]),
    14153: (3, [2, 29, 61]),
    28307: (2, [2, 14153]),
    881740404401: (3, [2, 5, 43, 1811, 28307]),
    20235942281002951: (3, [2, 3, 5, 17, 881740404401]),
    3823: (3, [2, 3, 7, 13]),
    42967: (3, [2, 3, 7, 11, 31]),
    51307: (5, [2, 3, 17, 503]),
    462207961584239743: (5, [2, 3, 23, 97, 227, 42967, 51307]),
    392278670244313775322559: (11, [2, 3, 37, 3823, 462207961584239743]),
    3067: (2, [2, 3, 7, 73]),
    15331: (2, [2, 3, 5, 7, 73]),
    829643: (2, [2, 11, 43, 877]),
    3343: (5, [2, 3, 557]),
    5167: (6, [2, 3, 7, 41]),
    1209129671: (7, [2, 5, 7, 3343, 5167]),
    14509556053: (5, [2, 3, 1209129671]),
    395428680229844082806414355529: (19, [2, 3, 31, 313, 3067, 15331, 829643, 14509556053]),
    2437: (2, [2, 3, 7, 29]),
    6737: (3, [2, 421]),
    141598267: (2, [2, 3, 31, 113, 6737]),
    60017: (3, [2, 11, 31]),
    895903: (3, [2, 3, 7, 83, 257]),
    40972290687463: (3, [2, 3, 127, 60017, 895903]),
    919664036770794499: (2, [2, 3, 29, 43, 40972290687463]),
    28561774143707721918965383993891: (2, [2, 3, 5, 2437, 141598267, 919664036770794499]),
}


def prime(q):
    if q <= 1000:
        assert q >= 2 and all(q % r for r in range(2, isqrt(q)+1))
        return
    a, factors = WITNESSES[q]
    v = q-1
    assert pow(a, v, q) == 1
    for f in factors:
        assert 1 < f < q and v % f == 0
        prime(f)
        assert gcd(pow(a, (q-1)//f, q)-1, q) == 1
        while v % f == 0:
            v //= f
    assert v == 1


def split(n):
    factors = []
    for f in list(range(2, 1001)) + sorted(WITNESSES):
        if n % f == 0:
            prime(f)
            factors.append(f)
            while n % f == 0:
                n //= f
    assert n == 1, n
    return factors


def read(stem, p):
    s = (HERE / (stem+'.txt')).read_text(encoding='ascii').splitlines()
    d, width = map(int, s[0].split())
    coeff = list(map(int, s[1].split()))
    rows = [list(map(int, line.split())) for line in s[2:]]
    assert len(rows) == len(coeff) == d+1 and coeff[-1] == 1
    assert all(len(row) == width for row in rows)
    assert all(0 <= x < p for row in rows+[coeff] for x in row)
    assert not any(apply(rows, coeff, p))
    return coeff, rows


def apply(rows, poly, p):
    assert len(rows) >= len(poly)
    return [sum(x*y for x, y in zip(col, poly)) % p
            for col in zip(*rows[:len(poly)])]


def trim(f):
    while f and not f[-1]:
        f.pop()
    return f


def divmodp(f, g, p):
    g = trim(g[:])
    q = [0]*max(0, len(f)-len(g)+1)
    r = trim(f[:])
    c = pow(g[-1], -1, p)
    while len(r) >= len(g):
        j = len(r)-len(g)
        q[j] = x = c*r[-1] % p
        for i, v in enumerate(g):
            r[i+j] = (r[i+j]-v*x) % p
        trim(r)
    return trim(q), r


def divide(f, g, p):
    q, r = divmodp(f, g, p)
    assert not r
    return q


def monic(f, p):
    s = pow(f[-1], -1, p)
    return [x*s % p for x in f]


def pgcd(f, g, p):
    f, g = trim(f[:]), trim(g[:])
    while g:
        f, g = g, divmodp(f, g, p)[1]
    return monic(f, p)


def packed(row):
    a = array('I', row)
    if sys.byteorder != 'little':
        a.byteswap()
    return int.from_bytes(a.tobytes(), 'little')


def digits(u, n):
    a = array('I')
    a.frombytes(u.to_bytes(4*n, 'little'))
    if sys.byteorder != 'little':
        a.byteswap()
    return a


def mul(a, b, p):
    if not a or not b:
        return []
    assert min(len(a), len(b))*(p-1)**2 < 2**32
    return trim([x % p for x in digits(packed(a)*packed(b), len(a)+len(b)-1)])


def scalar(h, rows, k, p):
    # Reversed polynomial times the ordinary generating series.
    n = len(h)-1
    assert h[0] and len(rows) >= n
    s = mul(h[::-1], [u[k] for u in rows[:n]], p)[:n]
    return monic(divide(h[::-1], pgcd(h[::-1], s, p), p)[::-1], p)


def det(rows, n, p):
    # Add normalized multiples to packed rows. A non-reduced
    # entry cannot exceed (p-1)+n*(p-1)^2 before it becomes a pivot.
    assert (p-1)+n*(p-1)**2 < 2**32
    assert len(rows) >= n and all(len(r) >= n for r in rows)
    a = [packed(r[:n]) for r in rows[:n]]
    v = 1
    for i in range(n):
        def entry(j):
            return (a[j] >> (32*i) & 0xffffffff) % p
        k = next((j for j in range(i, n) if entry(j)), None)
        if k is None:
            return 0
        if k != i:
            a[i], a[k] = a[k], a[i]
            v = -v
        c = entry(i)
        v = v*c % p
        t = pow(c, -1, p)
        row = packed([x*t % p for x in digits(a[i], n)])
        for j in range(i+1, n):
            a[j] += row*(-entry(j) % p)
    return v


class Quotient:
    """Packed residues modulo a fixed monic polynomial."""

    def __init__(self, h, p):
        n = self.n = len(h)-1
        assert h[-1] == 1 and n > 0
        self.p = p
        assert 2*n*(p-1)**2 < 2**32
        self.cols = []
        v = [(-x) % p for x in h[:-1]]
        for _ in range(n):
            self.cols.append(packed(v))
            v = [(u-w*v[-1]) % p for u, w in zip([0]+v[:-1], h)]
        self.one = 1
        self.x = 2**32 if n > 1 else (-h[0]) % p

    def product(self, a, b):
        n, p = self.n, self.p
        raw = a*b
        c = digits(raw >> (32*n), n)
        raw = (raw & ((1 << (32*n))-1)) + sum(
            (v % p)*u for v, u in zip(c, self.cols) if v)
        return packed([z % p for z in digits(raw, n)])

    def powers(self, N):
        self.squares = [self.x]
        while len(self.squares) < N.bit_length():
            u = self.squares[-1]
            self.squares.append(self.product(u, u))

    def power(self, t):
        v = 1
        while t:
            l = t & -t
            v = self.product(v, self.squares[l.bit_length()-1])
            t -= l
        return v


def certify(h, n, p, small=()):
    """Check the asserted least period. Also test selected subfactors."""
    assert n > 0 and h[0]
    primes = split(n)
    a = Quotient(h, p)
    a.powers(n)
    assert a.power(n) == 1
    for t in primes:
        v = a.power(n//t)
        assert v != 1
        if small:
            r = list(digits(v, a.n))
            r[0] = (r[0]-1) % p
            for q in small:
                assert divmodp(r, q, p)[1]
    for q in small:
        divide(h, q, p)
