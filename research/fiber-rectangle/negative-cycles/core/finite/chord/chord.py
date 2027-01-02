"""Exact one-letter cuts on an ordinary chord.
Coordinates are vectors over Q normalized by Hirose's primitive colors.
All words have the latest integration variable first. Letter -1 is dz/z.
An exponent 'e' at a boundary denotes exp(pi*i*e/N), with None for zero.
"""
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")


def compositions(w, r):
    for parts in combinations(range(1, w), r-1):
        yield tuple(b-a for a, b in zip((0,)+parts, parts+(w,)))


def word(comp, colors):
    return sum(((-1,)*(n-1)+(c,) for n, c in zip(comp, colors)), ())


def residue(x, p):
    x = F(x)
    return x.numerator * pow(x.denominator, -1, p) % p


class Chord:
    def __init__(self, p, m, start=None, end=2):
        assert p in (2, 3) and m >= 0
        self.p, self.m, self.h = p, m, 6-p
        self.q = p**m
        self.N = self.h*self.q
        self.start = (4 if p == 2 else self.N-2) if start is None else start
        self.end = end
        self.zero = (F(0),)*self.q
        self.units = tuple(tuple(F(i == j) for j in range(self.q))
                           for i in range(self.q))

    @cache
    def B(self, n, e):
        # I^a(0; 0^{n-1} 1; z) = -Li_n^a(z), in the depth-one basis.
        if e is None:
            return self.zero
        N, p, q, h = self.N, self.p, self.q, self.h
        e %= 2*N
        if e % 2:
            assert p == 3 and e % 3 != 0
            return tuple(F(1, 2**(n-1))*x-y for x, y in
                         zip(self.B(n, 2*e), self.B(n, e+N)))
        k = e//2
        if k == 0:
            if n == 1:
                return self.zero
            t = F(p**(n-1), 1-p**(n-1))
            return tuple(t*sum(u) for u in
                         zip(*(self.B(n, j*2*N//p) for j in range(1, p))))
        s = 1
        while k % p == 0:
            k //= p
            s *= p
        a = [0]*q
        for j in range(s):
            v = k+j*(N//s)
            sign = 1
            if v % h != 1:
                assert v % h == h-1
                sign = (-1)**(n-1)
                v = -v
            a[((1-v)//h) % q] += sign*s**(n-1)
        return tuple(map(F, a))

    @cache
    def span(self, n, k, c, x, y):
        out = self.B(n, None if x is None else x-2*self.h*c)
        inn = self.B(n, None if y is None else y-2*self.h*c)
        b = (-1)**k*comb(n-1, k)
        return tuple((j, b*(a-z)) for j, (a,z) in enumerate(zip(out, inn))
                     if a != z)

    def cuts(self, v):
        ends = (self.end,) + tuple(None if c == -1 else 2*self.h*c
                                   for c in v) + (self.start,)
        for j, c in enumerate(v):
            if c == -1:
                continue
            l = j
            while l > 0 and v[l-1] == -1:
                l -= 1
            r = j+1
            while r < len(v) and v[r] == -1:
                r += 1
            # Only cuts with at least one nonzero boundary contribute.
            for i in range(l, j+1):
                for t in (range(j+1, r+1) if i == l else [r]):
                    for col, a in self.span(t-i, t-1-j, c, ends[i], ends[t+1]):
                        yield (t-i, col), a, v[:i]+v[t:]

    @cache
    def row(self, v):
        # All successive cuts on one path word, in actual order of removal.
        if not v:
            return {():F(1)}
        z = {}
        for first, a, u in self.cuts(v):
            for s, b in self.row(u).items():
                key = (first,)+s
                z[key] = z.get(key, 0)+a*b
        return {k:a for k, a in z.items() if a}


def rank_mod(M, p):
    # Exact elimination over F_p.
    from flint import nmod_mat
    return nmod_mat([[residue(x, p) for x in row] for row in M], p).rank()


def status(ch, w, r):
    q = ch.q
    labels = [tuple(zip(t, c)) for t in compositions(w, r)
              for c in product(range(q), repeat=r)]
    def col(t):
        s, c = zip(*t)
        z = ch.row(word(s,c))
        return [z.get(j, 0) for j in labels]
    a = rank_mod([col(k) for k in labels], ch.p)
    assert a == len(labels) == q**r*comb(w-1, r-1)
    return a


def clear():
    for fun in (Chord.span, Chord.B, Chord.row):
        fun.cache_clear()


def test():
    for p, m, top in ((2,0,9),(2,1,6),(2,2,4),(2,3,3),
                      (3,0,9),(3,1,5),(3,2,3)):
        ch = Chord(p,m)
        total = 0
        blocks = 0
        for w in range(1, top+1):
            count = sum(status(ch, w, r) for r in range(1, w+1))
            assert count == ch.q*(1+ch.q)**(w-1)
            total += count
            assert total+1 == (1+ch.q)**w
            blocks += w
        print('N', ch.N, 'weight through', top, 'blocks', blocks,
              'full rank with Tate line in last weight', total+1, flush=True)
        clear()


if __name__ == "__main__":
    test()
