"""Certify positivity on the entire open interval, by exact integers.

First the two distinguished (uncharged) seats are ordered and separated.
Compare the resulting densities in their convolution basis. This proves
a finite-N measure inequality, without a sampling grid in distance.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import lcm, comb, factorial

if not __debug__:
    raise RuntimeError("Assertions are required.")


def charges(h, parity, extra):
    counts = {h-2*j: comb(h, j) for j in range(parity, h+1, 2)}
    counts[0] = counts.get(0, 0)+1+2*extra
    return tuple(sorted(counts.items()))


def ints(a):
    d = lcm(*(x.denominator for x in a))
    return d, [x.numerator*(d//x.denominator) for x in a]


class Kernel:
    def __init__(self, h, parity, extra, rates):
        self.charges = charges(h, parity, extra)
        N = sum(z for _, z in self.charges)+2
        assert N == 2**(h-1)+3+2*extra > 2*h
        self.size = N
        rows = list(product(*(range(z+1) for _, z in self.charges)))
        ids = {a: i for i, a in enumerate(rows)}
        self.rel, self.gap = [], []
        P, T = [0]*len(rows), [0]*len(rows)
        for i, a in enumerate(rows):
            t = sum(a)
            s = sum(q*j for (q, _), j in zip(self.charges, a))
            b = (t+1)*(N-t-1)+s
            rates[b].add(t)
            self.gap.append(b)
            assert b > 0
            self.rel.append([(z-a[j]+1, ids[a[:j]+(a[j]-1,)+a[j+1:]])
                             for j, (_, z) in enumerate(self.charges) if a[j]])
            P[i] = (sum(n*P[k] for n, k in self.rel[i])/(t*(N-t)+s)
                    if t else Q(1))
        for i in reversed(range(len(rows))):
            a = rows[i]
            t = sum(a)
            s = sum(q*j for (q, _), j in zip(self.charges, a))
            T[i] = (Q(1) if t+2 == N else
                    sum((z-a[j])*T[ids[a[:j]+(a[j]+1,)+a[j+1:]]]
                        for j, (_, z) in enumerate(self.charges)
                        if a[j] < z)/((t+2)*(N-t-2)+s))
        d, self.v = ints(P)
        e, self.out = ints(T)
        self.scale = d*e

    def read(self):
        return sum(x*y for x, y in zip(self.out, self.v))

    def step(self, rate):
        old = self.v
        self.v = [(rate-b)*z+sum(n*old[k] for n, k in rr)
                  for b, z, rr in zip(self.gap, old, self.rel)]


def path(H, t):
    """Independent unsplit path sum with variable pair of charges t,-t."""
    N = H.size
    data = dict(H.charges)
    for a in (t, -t):
        data[a] = data.get(a, 0)+1
    keys = tuple(data)

    @cache
    def total(rem):
        k = sum(rem)
        if k == 0:
            return Q(1)
        z = sum(m*total(rem[:j]+(m-1,)+rem[j+1:])
                for j, m in enumerate(rem) if m)/k
        if k == N:
            return z
        r = k*(N-k)
        return z*r/(r-sum(q*l for q, l in zip(keys, rem)))

    z = total(tuple(data.values()))
    total.cache_clear()
    return z


def run(h, extra=0, laplace=False):
    rates = defaultdict(set)
    E, O = [Kernel(h, parity, extra, rates) for parity in (0, 1)]
    N = E.size
    den = lcm(E.scale, O.scale)
    A, B = den//E.scale, den//O.scale
    schedule = [b for b in sorted(rates, reverse=True) for _ in rates[b]]
    cs = []
    for b in schedule:
        cs.append(A*E.read()-B*O.read())
        E.step(b)
        O.step(b)
    assert not any(E.v) and not any(O.v)
    print("h", h, "N", N, "states", len(E.v), len(O.v),
          "steps", len(cs), "positive", sum(t > 0 for t in cs),
          "negative", sum(t < 0 for t in cs))
    assert cs[0] > 0 and min(cs) >= 0
    if laplace:
        def LT(s):
            z = Q(0)
            for a, b in zip(reversed(cs), reversed(schedule)):
                z = (a+z)/(b+s)
            return z*Q(2*factorial(N-1), N*den)
        for t in range(0, h+1, 2):
            assert (LT(t)+LT(-t))/2 == path(E, t)-path(O, t) > 0
        print("independent Laplace checks", h//2+1)


if __name__ == "__main__":
    run(4, 0, True)
    run(4, 1, True)
    run(6, 0, True)
    print("PASS")
