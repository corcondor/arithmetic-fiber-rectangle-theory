"""Independent orbit generation and small algebra checks for sections 28.4BH-BS.

Python 3.10+, standard library. The computation does not certify the general
resolution of singularities or any integer-point bound.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, permutations, product
from math import prod, gcd
from pathlib import Path
from fractions import Fraction as QQ

from bipartite import group, actual_columns, burnside
from k4 import V, counts, four

if not __debug__:
    raise RuntimeError("Run without -O")
ROOT = Path(__file__).resolve().parent.parent
COL = actual_columns(4)[0]
X = tuple(COL.index((1,)+v) for v in V)
Y = tuple(COL.index((1,)+tuple(-z for z in v)) for v in V)


@lru_cache(maxsize=None)
def orbit_choices(active, actions, k):
    """Orbit representatives of k-subsets under the stabilizer of earlier levels."""
    unused = set(combinations(active, k))
    out = []
    while unused:
        s = min(unused)
        fix = []
        for a in actions:
            t = tuple(sorted(a[i] for i in s))
            unused.discard(t)
            if s == t:
                fix.append(a)
        out.append((s, tuple(i for i in active if i not in s), tuple(fix)))
    return tuple(out)


def profiles(n):
    # Generate in decreasing levels of the column multiplicities.
    a = [0]*8

    def walk(total, top, active, actions):
        if total == 0:
            yield tuple(a)
            return
        if not active or top*len(active) < total:
            return
        for h in range((total-1)//len(active)+1, min(top, total)+1):
            for k in range(1, min(len(active), total//h)+1):
                if total-k*h > (h-1)*(len(active)-k):
                    continue
                for chosen, rest, fix in orbit_choices(active, actions, k):
                    for i in chosen:
                        a[i] = h
                    yield from walk(total-k*h, h-1, rest, fix)
                    for i in chosen:
                        a[i] = 0
    yield from walk(n, n, tuple(range(8)), tuple(sorted(group(4))))


def compare(a, b):
    p, h, d, x = a
    q, k, e, y = b
    if p == q:
        return 0, [], []
    if sum(v*v for v in x) != sum(v*v for v in y):
        return 1, [], []
    if 0 in p+q:
        return 2, [], []
    signs = [s for s in [-1, 1] if d-3*h == s*(e-3*k)]
    assert signs
    if any(d == s*e for s in signs):
        return 3, [], []
    cand = [tuple(s*t for t in w) for s in signs for w in permutations(y)]
    if x in cand:
        return 4, [], []
    if tuple(-t for t in x) in cand:
        return 5, [], []
    heights, distances = [], []
    for z in cand:
        v = tuple(a-b for a, b in zip(x, z))
        m = sum(t*t for t in v)
        # All cleared denominators of I-2vv^t/(v^tv) at once.
        den = m//gcd(m, *(2*s*t for s in v for t in v))
        heights.append(den)
        distances.append(max(map(abs, v)))
        assert 2*den*gcd(*v)**2 == m
    return 6, heights, distances


def audit(n, want):
    data = defaultdict(list)
    for a in profiles(n):
        x, y = (tuple(a[i] for i in g) for g in (X, Y))
        t, p = four(x)
        u, q = four(y)
        d = sum(t)-sum(u)
        v = tuple(3*(s-z)-d for s, z in zip(t, u))
        data[counts(x, y)].append(((min(p,q), max(p,q)), sum(x)-sum(y), d, v, x, y))
    bins = [0]*9
    for key, points in sorted(data.items()):
        if len(points) == 1:
            continue
        for i, a in enumerate(points):
            res = [compare(a[:4], b[:4]) for j, b in enumerate(points) if i != j]
            kind = min(z[0] for z in res)
            bins[kind] += 1
            if kind == 6:
                height = min(x for _, hs, _ in res for x in hs)
                diff = min(x for _, _, ds in res for x in ds)
                bins[7] += height**2 <= n
                bins[8] += diff <= 3*n
                if n == 30:
                    print("n=30 residual", key, a[4:], "v", a[3], "min_H", height, "min_gap", diff)
    assert burnside(4, max(want))[n] == sum(map(len, data.values()))
    assert [n, sum(map(len, data.values())), *bins] == want[n]
    print("Full direct action on column types:", n, *bins, flush=True)


def e2(x):
    return sum(a*b for a,b in combinations(x, 2))


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def identities():
    for x in product(range(-5,6), repeat=3):
        if prod(x):
            h = tuple(QQ(prod(x),a*a) for a in x)
            assert prod(h) == prod(x)
            assert e2(h) == dot(x,x)
        if sum(x) == 0 and gcd(*x) == 1:
            h = dot(x,x)//2
            assert gcd(h, *(a*b for a in x for b in x)) == 1
            for t in [(1,3,8), (7,-1,1), (0,2,3)]:
                y = tuple(a-QQ(dot(t,x),h)*b for a,b in zip(t,x))
                assert sum(t) == sum(y) and e2(t) == e2(y)
        a,b,c = x
        g = (b*c,a*c,a*b)
        r = tuple(v**3 for v in x)
        det = a*(g[1]*r[2]-g[2]*r[1])-b*(g[0]*r[2]-g[2]*r[0])+c*(g[0]*r[1]-g[1]*r[0])
        assert abs(det) == abs((a*a-b*b)*(a*a-c*c)*(b*b-c*c))
        assert a*a+(b+c-a)**2-b*b-c*c == 2*(a-b)*(a-c)
    print("Reciprocal gradient, reflection, determinant, line identities checked.")



def check_example():
    examples = [((9,0,4,2),(1,3,5,6)), ((11,7,3,2),(0,1,2,4))]
    for x, y in examples:
        columns = [COL[j] for row, ids in [(x, X), (y, Y)]
                   for count, j in zip(row, ids) for _ in range(count)]
        ans = []
        for r in range(2, 5):
            neg = 0
            for row in combinations(range(4), r):
                for tail in permutations(row[1:]):
                    order = (row[0],)+tail
                    edges = [[z[a]*z[b] for z in columns]
                             for a,b in zip(order, order[1:]+order[:1])]
                    for cols in permutations(range(30), r):
                        if cols[0] < cols[-1]:
                            sign = 1
                            for edge, j in zip(edges, cols):
                                sign *= edge[j]
                            neg += sign < 0
            ans.append(neg)
        assert ans == [1231, 48656, 987432]
        print("Simple cycles:", x, y, ans)
    for l in range(1, 13):
        q = 2*l*(l-1)
        for r,s in product(range(5), repeat=2):
            v = []
            for i,(x, y) in enumerate(examples):
                a = tuple(z*l+r+i*q for z in x)
                b = tuple(z*l+s+(1-i)*q for z in y)
                assert sum(a+b) == 8*l*l+22*l+4*(r+s)
                v.append((counts(a,b), sorted([four(a)[1],four(b)[1]])))
            assert v[0][0] == v[1][0] and v[0][1] != v[1][1]
    print("Scaled pairs with padding:", 12*25)


if __name__ == "__main__":
    table = (ROOT/"results"/"directions.txt").read_text(encoding="utf-8").splitlines()[1:]
    want = {int(row.split()[0]): list(map(int,row.split())) for row in table}
    identities()
    check_example()
    for n in [5,8,10,13,15,16,19,24,30,34]:
        audit(n, want)
    print("PASS")
