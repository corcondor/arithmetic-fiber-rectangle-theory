"""Check integral spanning with and without fixed boundary.
Independent Python implementation using ordinary integer tuples.
Works on the sample triangulations and all edges of each ring.
"""
from pairs import SAMPLES, rings, sphere
from itertools import product

if not __debug__:
    raise RuntimeError("Enable assertions")


def sides(n, g):
    """Acyclicity by components, then connectivity by the edge count."""
    def dfs(v, forest, bits):
        if v == n:
            assert len(forest) == 2
            yield bits
            yield tuple(1-x for x in bits)
            return
        for x in range(1+(v != 0)):
            new, part = [], {v}
            for bit, comp in forest:
                meet = g[v].intersection(comp) if bit == x else ()
                if not meet:
                    new.append((bit, comp))
                elif len(meet) == 1:
                    part.update(comp)
                else:
                    break
            else:
                yield from dfs(v+1, new+[(x, part)], bits+(x,))
    return list(dfs(0, [], ()))


def check(s, w, fixed=()):
    """Exhibit a unit staircase on the free coordinates over Z."""
    dim = len(w)-len(fixed)-1
    omit = next(i for i,v in enumerate(w) if v == 1 and i not in fixed)
    take = [i for i in range(len(w)) if i != omit and i not in fixed]
    pivots, ref = [], {}
    if fixed:
        expected = {(b,d,z,z1) for b,d,z,z1 in product((0,1), repeat=4)
                    if b != d or z == z1 == 1-b}
        assert {tuple(u[i] for i in fixed) for u in s} == expected
    for attempt in range(dim+1):
        last = len(pivots)
        for u in s:
            x = tuple(u[i] for i in fixed)
            first = ref.setdefault(x,u)
            a = [u[i]-first[i] for i in take]
            for p,b in pivots:
                if a[p]:
                    a = [y-a[p]*z for y,z in zip(a,b)]
            for i,z in enumerate(a):
                if abs(z)==1:
                    pivots.append((i, [y*z for y in a]))
                    break
            if len(pivots)==dim:
                return
        if len(pivots)==last:
            break
    raise AssertionError((fixed,len(pivots),dim))


def trial(model):
    n, _, edges, _ = model
    g = [set() for _ in range(n)]
    for i,j in edges:
        g[i].add(j)
        g[j].add(i)
    w = [len(r)//2-1 for r in g]
    s = sides(n,g)
    assert all(sum(w[i] for i,x in enumerate(u) if x)==n-3 for u in s)
    check(s,w)
    for i,j in edges:
        x,y = sorted(g[i]&g[j])
        check(s,w,(i,j,x,y))
    return n,len(s)//2,len(edges)


if __name__=="__main__":
    print("n tours edge tests")
    for _,row,_ in SAMPLES:
        print("sample",*trial(sphere(row)))
    for k in range(2,10):
        info = trial(rings(k)[0])
        assert info[1] == (k+2)*2**(k-1)
        print("ring",*info)
    print("PASS: integral spans and all ten local prescriptions")
