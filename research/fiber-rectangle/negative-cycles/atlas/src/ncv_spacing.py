"""Exact coordinate gcds of negative cycle counts, by expansion and by enumeration.

No dependencies beyond the Python 3.10+ standard library. The check enumerates
signings modulo switching (it does not identify isomorphic signings).
"""
from collections import Counter
from functools import reduce
from itertools import permutations, combinations
from math import factorial, comb, gcd, perm

if not __debug__:
    raise RuntimeError("Run without -O")


def exponent_complete(n, j):
    assert 3 <= j <= n
    return j-2+(n-j).bit_count()-max(i.bit_count() for i in range(n-j, n-1))


def ord_choose(n, j):
    return j.bit_count()+(n-j).bit_count()-n.bit_count()


def bip_shapes(j):
    # equal numbers k of objects with like endpoints after filling the j+j
    # vertices; p, q of those on each side are nontrivial, c are mixed.
    for k in range(j):
        for p in range(min(k, j-k)+1):
            for q in range(min(k, j-k-p)+1):
                for c in range(int(p+q == 0), j-k-p-q+1):
                    yield k, p, q, c


def coefficient(r, n, j, k, p, q, c):
    h = 2*j-2*k-c
    row = comb(r-j+k-p, k-p)
    col = comb(n-j+k-q, k-q)
    if k == 0:
        ext = factorial(c-1)
    else:
        tw = ((1 << (p+q))*factorial(k-1)*factorial(k)
              *perm(2*k+c-1, c))
        assert tw % 2 == 0
        ext = tw//2
    return row*col*ext*(1 << (h-1))


def exponent_bip(r, n, j):
    assert 2 <= j <= r <= n
    return min(2*j-2+p+q-k.bit_count()-(2*k+c-1).bit_count()
               +ord_choose(r-j+k-p, k-p)+ord_choose(n-j+k-q, k-q)
               for k, p, q, c in bip_shapes(j))


def masks_complete(n):
    # vertex 0 switches all its incident signs to +1.
    bits = {e: 1 << i for i, e in enumerate(combinations(range(1, n), 2))}
    for j in range(3, n+1):
        counts = Counter()
        for v in combinations(range(n), j):
            for p in permutations(v[1:]):
                if p[0] > p[-1]:
                    continue
                w = (v[0],) + p
                mask = sum(bits.get((min(x, y), max(x, y)), 0)
                           for x, y in zip(w, w[1:]+w[:1]))
                counts[mask] += 1
        assert sum(counts.values()) == perm(n, j)//(2*j)
        yield j, counts


def masks_bip(r, n):
    # First row and column have only positive signs.
    for j in range(2, r+1):
        counts = Counter()
        for row in combinations(range(r), j):
            for p in permutations(row[1:]):
                x = (row[0],)+p
                for y in permutations(range(n), j):
                    if y[0] > y[-1]:
                        continue
                    mask = 0
                    for i in range(j):
                        for v in (y[i], y[i-1]):
                            if x[i] and v:
                                mask |= 1 << ((x[i]-1)*(n-1)+v-1)
                    counts[mask] += 1
        assert sum(counts.values()) == perm(r, j)*perm(n, j)//(2*j)
        yield j, counts


def all_counts(bits, counts):
    # Walsh transform of the multiset of cycle monomials.
    size = 1 << bits
    a = [counts[i] for i in range(size)]
    total = sum(a)
    for b in range(bits):
        stride = 1 << b
        for i in range(0, size, stride*2):
            for k in range(i, i+stride):
                a[k], a[k+stride] = a[k]+a[k+stride], a[k]-a[k+stride]
    assert a[0] == total
    return [(total-y)//2 for y in a]


def check():
    # Test all terms without the valuation shortcut.
    for n in range(3, 45):
        for j in range(3, n+1):
            g = 1 << (j-1)
            for i in range(1, j):
                for p in range(1, min(i, j-i)+1):
                    g = gcd(g, (1 << (i+p-2))*factorial(j-i-1)*comb(n-i-p, j-i-p))
            assert (1 << exponent_complete(n, j)) == g
    tested = 0
    for r in range(2, 16):
        for n in range(r, 22):
            for j in range(2, r+1):
                g = 1 << (2*j-1)
                for k, p, q, c in bip_shapes(j):
                    g = gcd(g, coefficient(r, n, j, k, p, q, c))
                    tested += 1
                assert g == 1 << exponent_bip(r, n, j)
    print("Forest coefficient gcds: complete through 44, bipartite terms", tested)
    total = 0
    for n in range(3, 8):
        size = comb(n-1, 2)
        vals = []
        for j, masks in masks_complete(n):
            g = reduce(gcd, all_counts(size, masks))
            assert g == 1 << exponent_complete(n, j)
            vals.append(g)
        print("complete", n, 1 << size, *vals)
        total += 1 << size
    for r in range(2, 6):
        for n in range(r, 9):
            size = (r-1)*(n-1)
            if size > 16:
                continue
            vals = []
            for j, masks in masks_bip(r, n):
                g = reduce(gcd, all_counts(size, masks))
                assert g == 1 << exponent_bip(r, n, j)
                vals.append(g)
            print("bipartite", r, n, 1 << size, *vals)
            total += 1 << size
    print("Total normalized signings:", total)
    print("PASS")


if __name__ == "__main__":
    check()
