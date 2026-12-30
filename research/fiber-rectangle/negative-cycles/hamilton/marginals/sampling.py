"""Exact small field laws and a common Y measurement setting.
Original idea by Yuta Shibahara (corcondor). Joint research with AI.
Run with assertions enabled. Only the Python standard library is needed.
"""
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod


def law(columns):
    """Multiplicities for S = sum eps_j v_j over all independent signs."""
    k = len(columns[0])
    mass = Counter({(0,)*k: 1})
    for v in columns:
        out = Counter()
        for s, count in mass.items():
            for sig in (-1, 1):
                out[tuple(x+sig*y for x, y in zip(s, v))] += count
        mass = out
    assert sum(mass.values()) == 1 << len(columns)
    return mass


def exact_setting(k, columns, mass):
    # exp(2 i tau) = (399 + 40 i)/401, in the positive cosine range
    # for k <= 4. Use integral numerators and common denominators.
    n = len(columns)
    power = {0: (1, 0)}
    for t in range(1, n+1):
        x, y = power[t-1]
        power[t] = (399*x-40*y, 40*x+399*y)
        power[-t] = (power[t][0], -power[t][1])

    def scaled(t, degree, axis):
        return 401**(degree-abs(t)) * power[t][axis]

    expectations = {}
    for r in range(1, k+1):
        for rows in combinations(range(k), r):
            # The Hamiltonian sign gives -sin(2 tau S_i) for each Y.
            val = sum(c*prod(-scaled(s[i], n, 1) for i in rows)
                      for s, c in mass.items())
            field = Q(val, (2*401**r)**n)
            if r % 2:
                assert field == 0
                continue
            # Direct complementary density-matrix entries.
            corr = 0
            for signs in product((-1, 1), repeat=r):
                args = [sum(z*v[i] for z, i in zip(signs, rows)) for v in columns]
                x = prod(scaled(t, r, 0) for t in args)
                assert x > 0
                corr += prod(signs)*x
            observed = Q((-1)**(r//2)*corr, 2**r * 401**(n*r))
            assert field == observed
            expectations[rows] = field
    return expectations


def experiment(k, copies):
    anchored = [(1,)+x for x in product((1, -1), repeat=k-1)]
    d = 1 if k >= 4 else 2
    tables = [copies*anchored + d*[x for x in anchored if prod(x) == sig]
              for sig in (1, -1)]
    n = len(tables[0])
    assert n == (2*copies+d)*2**(k-2)
    m1, m2 = [law(t) for t in tables]
    diff = sum(abs(m1[x]-m2[x]) for x in m1.keys() | m2.keys())
    tv = Q(diff, 2**(n+1))
    with localcontext() as ctx:
        ctx.prec = 40
        affinity = sum(Decimal(m1[x]*m2[x]).sqrt() for x in m1) / (1 << n)
        hsq = 2*(1-affinity)
        assert 0 < hsq/2 <= Decimal(tv.numerator)/tv.denominator <= hsq.sqrt()
        print("k =", k, "n =", n, "support sizes", len(m1), len(m2),
              "TV", tv, "H^2", format(hsq, ".12f"))
    left, right = [exact_setting(k, table, counts)
                   for table, counts in zip(tables, (m1, m2))]
    assert [I for I in left if left[I] != right[I]] == [tuple(range(k))]
    with localcontext() as ctx:
        ctx.prec = 32
        value = left[tuple(range(k))]-right[tuple(range(k))]
        print("contrast at order k", format(Decimal(value.numerator)/value.denominator,
                                            ".10E"))
    # Every peak of the common part has the right phase on both supports.
    peaks = [u for u in product(range(4), repeat=k) if not sum(u) % 2]
    assert len(peaks) == 4**k//2
    # s - sum v is in the span of 2v. Check all generators and both sums.
    sums = [tuple(map(sum, zip(*table))) for table in tables]
    for u in peaks:
        assert all(sum(x*y for x, y in zip(u, v)) % 2 == 0 for v in anchored)
        assert sum(x*(y-z) for x, y, z in zip(u, *sums)) % 4 == 0


if __name__ == "__main__":
    for k, copies in ((2, 1), (2, 6), (4, 1), (4, 2)):
        experiment(k, copies)
    print("Exact field and Y-correlation identities and phase tests passed")
