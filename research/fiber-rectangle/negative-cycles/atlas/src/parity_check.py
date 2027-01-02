"""Independent checks for parity.tex. No data files or packages required.
Run python -B src/parity_check.py [--quick]. All divisions precede reduction.
"""
from collections import Counter
from functools import lru_cache
from fractions import Fraction
from itertools import combinations
from math import comb, factorial, prod
from random import Random
import sys

if not __debug__:
    raise RuntimeError("Checks need assertions. Omit -O.")


def graph(n, edges):
    a = [0] * n
    for i, j in edges:
        assert 0 <= i < n and 0 <= j < n and i != j and not (a[i] >> j & 1)
        a[i] |= 1 << j
        a[j] |= 1 << i
    return a


def reduced(n, code):
    edges = []
    for i in range(2, n):
        for j in range(1, i):
            if code & 1:
                edges.append((i, j))
            code >>= 1
    assert code == 0
    return graph(n, edges)


def counts(a):
    # Ordinary integer matching counts. The first vertex is isolated or covered.
    @lru_cache(None)
    def go(s):
        if not s:
            return (1,)
        t = s & -s
        w = s ^ t
        m = list(go(w))
        if s.bit_count() % 2 == 0:
            m.append(0)
        y = a[t.bit_length()-1] & w
        while y:
            j = y & -y
            y -= j
            for k, c in enumerate(go(w ^ j), 1):
                m[k] += c
        return tuple(m)
    return go((1 << len(a))-1)


def ncv(a):
    # Sum signs of simple paths by set and endpoint, fixing the least vertex.
    # Each unoriented cycle is visited twice. Nothing uses path forests.
    n = len(a)
    sums = [0]*(n+1)
    for z in range(n-2):
        sub = n-z-1
        signs = [[1-2*((a[i] >> j) & 1) for j in range(z+1, n)]
                 for i in range(z, n)]
        dp = [[0]*sub for _ in range(1 << sub)]
        for t, val in enumerate(signs[0]):
            dp[1 << t][t] = val
        for s in range(1, 1 << sub):
            k = s.bit_count()+1
            for j, v in enumerate(dp[s]):
                if not v:
                    continue
                if k >= 3:
                    sums[k] += signs[0][j]*v
                r = ((1 << sub)-1) ^ s
                while r:
                    t = r & -r
                    r -= t
                    i = t.bit_length()-1
                    dp[s | t][i] += v*signs[j+1][i]
    b = [0]*(n+1)
    for j in range(3, n+1):
        z = comb(n, j)*factorial(j-1)-sums[j]
        assert z >= 0 and z % 4 == 0
        b[j] = z//4
    return b


def predicted(n, b):
    assert n % 2 == 1 and n >= 3
    u = b[3] % 2
    v = (b[3]-(n-2)*u)//2 % 2
    if n < 5:
        return (1, u)
    x = b[4]-(n-3)*b[3]
    y = b[5]-(n-4)*b[4]
    assert x % 4 == y % 4 == 0
    x //= 4
    y //= 4
    t = (x+(u+1)*v) % 2
    h = (y*(y-1)//2+u*x+(n-3)//2*v) % 2
    if n == 5:
        return (1, u, v)
    w = b[7]-2*(n-6)*b[6]+(n-6)*(n-5)*b[5]
    assert w % 16 == 0
    s = (w//16+u*h+(u+v)*t) % 2
    return (1, u, v, t, h, s)[:1+n//2]


def polynomial(a):
    return tuple(x % 2 for x in counts(a))


def test(a):
    b = ncv(a)
    p = polynomial(a)
    assert p[:6] == predicted(len(a), b), (p, b)
    return b, p


def bits(p):
    return sum(x << i for i, x in enumerate(reversed(p)))


def remainder(f, g):
    while f.bit_length() >= g.bit_length():
        f ^= g << (f.bit_length()-g.bit_length())
    return f


def divide(f, g):
    z = 0
    while f.bit_length() >= g.bit_length():
        w = f.bit_length()-g.bit_length()
        f ^= g << w
        z |= 1 << w
    assert not f
    return z


def law(f):
    """Probability of a given monic polynomial, x is represented by 2."""
    d = f.bit_length()-1
    a = Fraction(1, 2**d)*prod(1-Fraction(1, 4**j) for j in range(1, d+1))
    for g in range(2, 1 << (d//2+1)):
        if f == 1 or 2*(g.bit_length()-1) > f.bit_length()-1:
            break
        j = 0
        while not remainder(f, g):
            j += 1
            a /= 1-Fraction(1, 4**(j*(g.bit_length()-1)))
            f = divide(f, g)
    if f != 1:
        a /= 1-Fraction(1, 4**(f.bit_length()-1))
    return a


def path(start, k):
    return [(i, i+1) for i in range(start, start+k)]


def arms(a, b, c):
    e = []
    s = 1
    for k in (a, b, c):
        e.append((0, s))
        e.extend(path(s, k-1))
        s += k
    return e


def sharp(quick):
    examples = [(1, 3, [], [(0, 1)]),
                (2, 3, [], [(0, 1), (2, 3)]),
                (3, 4, path(0, 2)+path(3, 2), path(0, 3)+[(4, 5)]),
                (4, 5, path(0, 6), arms(1, 2, 2)+[(6, 7)]),
                (5, 7, path(0, 6)+[(6, 0), (0, 7), (8, 9)], arms(3, 3, 3))]
    for i, k, e, f in examples:
        for n in [2*i+1] if quick else [2*i+1, 2*i+3]:
            a, c = graph(n, e), graph(n, f)
            b, p = test(a)
            b2, p2 = test(c)
            assert p[i] != p2[i] and b[:k] == b2[:k] and b[k] != b2[k]
            print("first", i, n, k, b[3:k], b[k], b2[k], counts(a), counts(c))
    common = [128, 1072, 7712, 51456, 308944, 1621696, 7206304,
              25944832, 70762112, 129729536, 119751424]
    for (code, top), last in zip([(20165065468906055, 2034),
                                  (24877632838052431, 3016)], (1, 0)):
        assert code < 2**55 and top % 2 == 0
        a = reduced(13, code + (top << 54))
        b, p = test(a)
        assert b[3:] == common and p == (1, 0, 0, 0, 0, 1, last), (b[3:], p)
        print("same NCV at n=13", code, top, counts(a), p)



def gcd(f, g):
    while g:
        f, g = g, remainder(f, g)
    return f


def mask_rank(vs):
    basis = []
    for x in vs:
        for y in basis:
            x = min(x, x ^ y)
        if x:
            basis.append(x)
            basis.sort(reverse=True)
    return len(basis)


def symplectic_rank(m):
    # Degree of the relation for the vector e_0, B = I + all-ones.
    n = len(m)
    v = 1
    basis = []
    while True:
        w = v
        for y in basis:
            w = min(w, w ^ y)
        if not w:
            return len(basis)
        basis.append(w)
        basis.sort(reverse=True)
        v = sum(((r & v).bit_count() % 2) << i for i, r in enumerate(m))
        if v.bit_count() % 2:
            v ^= (1 << n)-1


def deck(a):
    # Delete one vertex by isolating it: the counts are unchanged,
    # and the degree n/2 term is automatically zero.
    return tuple(bits(polynomial([0 if j == i else row & ~(1 << i)
                                  for j, row in enumerate(a)])[:-1])
                 for i in range(len(a)))


def lift(dk):
    n = len(dk)
    D = n//2-1
    k = 0
    for f in dk:
        assert f.bit_length() == D+1
        k = gcd(f, k)
    t = k.bit_length()-1
    r = D-t
    cols = [sum(((divide(f, k) >> i) & 1) << j for j, f in enumerate(dk))
            for i in range(r+1)]
    assert mask_rank(cols) == r+1 and cols[-1] == (1 << n)-1
    for u in cols:
        for v in cols:
            assert (u & v).bit_count() % 2 == 0
    count = 2**comb(2*D-r, 2)*law(k)
    assert count.denominator == 1
    return r, int(count)


def frames(D, r):
    return prod(2**(2*D-i)-2**i for i in range(r))


def decks(quick):
    for D in (0, 1, 2):
        n = 2*D+2
        size = 2**comb(n-1, 2)
        freq = Counter(deck(reduced(n, mask)) for mask in range(size))
        unl = {tuple(sorted(z)) for z in freq}
        rcts = Counter()
        mult = Counter()
        for u, z in freq.items():
            r, cnt = lift(u)
            assert z == cnt
            rcts[r] += 1
            mult[z] += 1
        assert all(rcts[r] == 2**D*frames(D, r) for r in range(D+1))
        print("deck", n, size, len(freq), len(unl), sorted(rcts.items()), sorted(mult.items()))
    for D in range(1, 10 if quick else 12):
        size = 2**comb(2*D+1, 2)
        assert sum(2**r*frames(D, r)*2**comb(2*D-r, 2)
                   for r in range(D+1)) == size
    rng = Random(2901)
    for n in (8, 10, 12):
        for _ in range(5 if quick else 110):
            g = reduced(n, rng.randrange(2**comb(n-1, 2)))
            lift(deck(g))
        print("larger deck", n, 5 if quick else 110)


def laws(quick):
    for d in (1, 2, 3):
        n = 2*d+1
        h = Counter()
        size = 1 << comb(n-1, 2)
        for k in range(size):
            a = reduced(n, k)
            p = polynomial(a)
            h[bits(p)] += 1
            if n < 7 or k % (997 if quick else 113) == 0:
                assert test(a)[1] == p
        assert len(h) == 2**d
        for f, t in h.items():
            assert law(f) == Fraction(t, size), (d, f, t)
        print("law", n, size, sorted(h.items()))
    for d in range(1, 10 if quick else 13):
        assert sum(law(f) for f in range(2**d, 2**(d+1))) == 1
    for d in (1, 2, 3):
        n = 2*d
        q = 1 << comb(n, 2)
        hist = Counter()
        for g in range(q):
            a = [r >> 1 for r in reduced(n+1, g)[1:]]
            hist[symplectic_rank(a)] += 1
        for k in range(1, d+1):
            assert Fraction(sum(v for t, v in hist.items() if t >= k), q) == prod(
                1-Fraction(1, 4**(d-r)) for r in range(1, k))
        print("rank", n, q, sorted(hist.items()))


def other(quick):
    rng = Random(20261229)
    for n in [7, 9, 11]:
        samples = 6 if quick else 90
        for _ in range(samples):
            e = [(i, j) for i, j in combinations(range(n), 2) if rng.randrange(2)]
            a = graph(n, e)
            b, p = test(a)
            u = rng.randrange(1 << n)
            g = graph(n, [(i, j) for i, j in combinations(range(n), 2)
                          if ((a[i] >> j) ^ (u >> j) ^ (u >> i)) & 1])
            assert p == polynomial(g)
        print("switching", n, samples)
    # The empty graph and a star are switching equivalent.
    assert test(graph(5, []))[1] == test(graph(5, [(0, j) for j in range(1, 5)]))[1]
    s = [graph(6, []), graph(6, [(0, j) for j in range(1, 6)])]
    assert ncv(s[0]) == ncv(s[1]) and polynomial(s[0]) != polynomial(s[1])


if __name__ == "__main__":
    small = "--quick" in sys.argv
    sharp(small)
    other(small)
    laws(small)
    decks(small)
    print("PASS")
