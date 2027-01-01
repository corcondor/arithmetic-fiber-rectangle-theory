"""Independent checks of the adjacent-bit theorem. Python >=3.10, stdlib.

For the finite pair the full normalized dual rows are computed modulo
a power of two with explicit precision loss. For the large examples the
valuation is evaluated by the binomial criterion, not by generating L_m.
"""
from functools import lru_cache
from collections import Counter
from check import seed, row
from laurent import expand

if not __debug__:
    raise SystemExit('Enable assertions')


@lru_cache(None)
def R(m, d):
    return expand(d, m)[0].get(0, 0)


def v(n):
    assert n
    return (n & -n).bit_length()-1


def small_pair():
    F, K = seed(324, 210)
    for m, h in [(196, 0), (324, 1)]:
        h0, a = row(m, F, K, 210)
        assert h0 == h and min(a) == -1
        indices = [k for k in range(1, m+1) if a[k-1] == -1]
        assert indices == [4, 68]
        print('dual row', m, 'indices', indices, 'v(h)', h)


def family(b):
    assert b >= 9
    D = 1 << b
    J = 8*D**2
    nbits = b+3
    modulus = 1 << nbits
    # m mod 2^(b+5) suffices to determine R(m)/4 mod 2^(b+3).
    mask = 4*modulus - 1
    hist = Counter()
    exceptional = []
    images = {1: set(), 3: set()}
    examples = {}
    for r in range(1,4*D,2):
        rho = J//2 + r*D
        m1, m2 = rho+J, rho+2*J
        assert m1 ^ m2 == 3*J and m1.bit_count() == m2.bit_count()
        u = (m2//D)**2 * (m2+1) * (R(m2 & mask, nbits+2)//4) % modulus
        assert u % 8 == 5
        images[r % 4].add(u)
        if u == 5:
            exceptional.append(r)
            continue
        N = v(5-u)-1
        # Count the low borrows for C0 independently of the product rule.
        # Need ell+1 low places plus N+1 more to see the borrow stop.
        T = 2*m2-1-J*u
        k = m2-1
        places = 2*b+3+1+N+1
        assert (T % (1<<places)) >= k
        count = sum(T%(1<<j)<k%(1<<j) for j in range(1, places+1))
        assert count == rho.bit_count()+N and 10*(count-b+2)<D//2
        hist[N] += 1
        examples.setdefault(N,(r,m1,m2))
    assert images[1] == images[3] == set(range(5,modulus,8))
    assert hist == {N: 1<<(b+2-N) for N in range(2,b+2)}
    assert len(exceptional)==2
    print('b',b,'multiplicities',sorted(hist.items()),'unclassified r',exceptional)
    print('N',b+1,'first (r,m1,m2)', examples[b+1])


if __name__=='__main__':
    small_pair()
    for b in (9,10):
        family(b)
