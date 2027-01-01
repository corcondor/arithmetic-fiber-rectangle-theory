"""Exact recovery of the original integer using disjoint variable pairs.

Compute coefficients on every symmetric orbit before assigning any Lie
values. The second check obtains the polynomial input from unequal grids
or unequal polarized symbols. No support or sign test uses floating point.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import comb
from hooks import input_poly, orbit, partitions

if not __debug__:
    raise RuntimeError("Assertions are required.")


@cache
def assign(k, b):
    """One coefficient of the projected generating function in b pairs.

    b is the tuple of positive half-exponents on the pair differences.
    Every input position used must have power >=2. Coefficients are in
    ordinary monomial-symmetric coordinates, per labelled monomial.
    """
    if not b:
        return {(): 1} if k == 0 else {}
    if not len(b) <= k <= 2*len(b):
        return {}
    row = Counter()
    p = 2*b[0]
    for a, z in assign(k-1, b[1:]).items():
        row[tuple(sorted(a+(p,)))] += 2*z
    for a, z in assign(k-2, b[1:]).items():
        for r in range(2, p-1):
            row[tuple(sorted(a+(r, p-r)))] += (-1)**r*z
    return row


def q_rows(k, d):
    rows = {}
    for b in range((k+1)//2, k+1):
        z = Counter()
        for r in partitions(d, b, 1):
            count = orbit(r)
            for a, v in assign(k, r).items():
                z[tuple(x-2 for x in a)] += count*v
        rows[b] = z
    assign.cache_clear()
    return rows


def checks(m, numerical=False):
    k, d = m+1, 2*m+1
    rows = q_rows(k, d)
    patterns = partitions(2*m, k)
    # Work first in the abstract coefficient space.
    for a in patterns:
        z = sum(Q((-1)**(k-b)*r[a], b) for b, r in rows.items())
        assert k*z == 2*orbit(a)
        # Fourier identity on the sign cube used in the even-depth reduction.
        if m % 2 == 0:
            u = sum(Q((-4)**j*comb(m//2, j)*rows[k-j][a], comb(k-j, j))
                    for j in range(m//2+1))
            expected = 0 if sum(i % 2 for i in a) < m else 2**k*orbit(a)//k
            assert u == expected, (m, a, u, expected)
    if not numerical:
        print("formal depth", m, "coordinates", len(patterns))
        return
    P = input_poly(m)
    # The rows below represent Q_b / (sigma D_m h!).
    z = {b: sum(P[t]*r[t] for t in patterns) for b, r in rows.items()}
    a = sum(Q((-1)**(k-b)*k, 2*b)*v for b, v in z.items())
    assert 4**(m-1)*a == [-36, 1728, 144000, 35500032,
                              4090576896, -37650421776384, -187894830012825600][m-2]
    if m % 2 == 0:
        assert sum(Q((-4)**j*comb(m//2, j)*z[k-j], comb(k-j, j))
                   for j in range(m//2+1)) == 0
    print("m", m, "Q_b/(sigma*D*h!)", *z.values(), "L", a*4**(m-1), flush=True)


def shell(h):
    """Independent count of W_r on Hamming shells at exact fugacity 2."""
    d = h//2
    for r in range(d+1):
        s = 0
        for j in range(h+1):
            K = sum((-1)**i*comb(j, i)*comb(h-j, 2*r-i) for i in range(2*r+1))
            # A shell with a marked minus set of size j and i negative
            # entries on the positive-spin half has exponent 4i-2j.
            s += K*sum(comb(d, i)*comb(d, j-i)*Q(2)**(4*i-2*j)
                       for i in range(j+1))
        assert Q((-1)**r*s, 2**h*comb(d, r)) == Q(5, 4)**h*Q(3, 5)**(2*r)


if __name__ == "__main__":
    for m in range(2, 13):
        checks(m, m <= 7)
        shell(4*m+2)
    print("All one-pair shell identities for the indicated h passed")
    print("PASS")
