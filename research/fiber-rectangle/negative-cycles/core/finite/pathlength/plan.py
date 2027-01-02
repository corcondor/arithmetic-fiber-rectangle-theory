"""Exact dependency graph for the ordinary endpoint reduction.

The forms are dz/(z-a), with latest letter on the left.
Zero and one are fixed endpoints. New labels are 4, 9, 16, ...
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import isqrt

if not __debug__:
    raise RuntimeError("Enable assertions.")


def as_word(index):
    return tuple(b for k in index for b in (0,)*(k-1)+(1,))


@cache
def standard(w):
    label = {}
    return tuple(label.setdefault(x, len(label)+2)**2 if x not in (0,1) else x for x in w)


@cache
def pole(a, b, c, d):
    # Pole of d log((1-t)(a-b)+t(c-d)). Equal labels move together.
    assert (a == b) == (c == d)
    if a-b == c-d:
        return None
    u = F(a-b, a-b-c+d)
    assert u and u != 1
    return u


def remove(w, i):
    return w[:i]+w[i+1:]


@cache
def children(a, b):
    # Combine identical rows before truncating a series.
    A, B = (1,)+a+(0,), (1,)+b+(0,)
    p = [pole(*A[i:i+2], *B[i:i+2]) for i in range(len(A)-1)]
    c = Counter()
    for i in range(len(a)):
        if p[i] == p[i+1]:
            continue
        u, v = remove(a,i), remove(b,i)
        if p[i] is not None:
            c[p[i],u,v] += 1
        if p[i+1] is not None:
            c[p[i+1],u,v] -= 1
    return tuple((q,u,v,n) for (q,u,v),n in c.items() if n)


def free(w):
    return len(set(w)-{0,1})


def lifts(w):
    kinds = [(0,) if x == 0 else (isqrt(x),-isqrt(x)) for x in w]
    for y in product(*kinds):
        assert tuple(j*j for j in y) == w
        yield y


class Plan:
    def __init__(self):
        self.canon = {}
        self.rows = {}
        self.values = set()

    def motion(self, a, b):
        if (a,b) in self.rows:
            return
        assert standard(a) == standard(b)
        self.rows[a,b] = row = children(a,b)
        for q,u,v,n in row:
            self.want(u)
            self.motion(u,v)

    def want(self, v):
        if v in self.values:
            return
        self.values.add(v)
        a = standard(v)
        if a != v:
            self.want(a)
            self.motion(a,v)
            return
        if not a or all(x==1 for x in a) or not any(a):
            self.canon[a] = None
            return
        z = a.count(0)
        k = free(a)
        length = len(a)
        roots = list(lifts(a))
        copies = 0
        for b in roots:
            g = standard(b)
            if g == a:
                copies += 1
            else:
                assert free(g) > k
                self.want(g)
            self.motion(g,b)
        assert copies == 2**k
        # Tangent at 1 changes speed under squaring.
        j = 0
        while j < length and a[j] == 1:
            j += 1
            self.want(a[j:])
        self.canon[a] = (j, roots, 2**z, 2**(z+k)-1)

    def stats(self):
        active = [r for r in self.rows.values() if r]
        p = sorted({q for row in active for q,u,v,n in row})
        return (len(self.canon),len(self.values),len(active),sum(map(len,active)),len(p))


if __name__ == '__main__':
    for x in [(3,), (3,2), (5,3), (3,5), (5,3,3), (8,2,1,1)]:
        t = Plan()
        t.want(as_word(x))
        print(x, t.stats(), flush=True)
