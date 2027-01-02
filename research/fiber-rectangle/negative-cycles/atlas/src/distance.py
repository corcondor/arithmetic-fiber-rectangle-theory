"""Exact checks on the distance formulas in sections 37.113--131.
Plain Python 3.10+. --quick uses smaller ranges. No numerical fit is used
in the proofs. Graphs are lists of bit masks. A set bit means negative.
"""
import itertools as it
import math
import random
import sys

if not __debug__:
    raise RuntimeError("enable assertions")


def graph(n, edges):
    rows = [0]*n
    for i, j in edges:
        assert i != j
        rows[i] ^= 1 << j
        rows[j] ^= 1 << i
    return rows


def add(x, y):
    return [a^b for a, b in zip(x, y, strict=True)]


def mv(A, v):
    return sum((((r & v).bit_count() & 1) << i) for i, r in enumerate(A))


def entries(n):
    return it.combinations(range(n), 2)


def counts(g):
    """Independent definition via triangles."""
    n = len(g)
    c = [[0]*n for _ in range(n)]
    for i, j, k in it.combinations(range(n), 3):
        if ((g[i]>>j) ^ (g[j]>>k) ^ (g[k]>>i)) & 1:
            for u, v in ((i,j),(i,k),(j,k)):
                c[u][v] += 1
                c[v][u] += 1
    return c


def eulerian(c):
    g = [sum((u & 1) << j for j, u in enumerate(row)) for row in c]
    assert all(x.bit_count()%2 == 0 for x in g)
    return g


def distance(c, b, perm=None):
    n = len(c)
    p = list(range(n)) if perm is None else perm
    return sum((c[i][j]-b[p[i]][p[j]]) % 4 != 0 for i,j in entries(n))


def num_all_same(g, i, j, k):
    # For l outside, require triangles ijl = jkl = kil.
    ij, jk, ki = (g[i]>>j)&1, (g[j]>>k)&1, (g[k]>>i)&1
    diff = (g[i]^g[k]^-(ij^jk)) | (g[j]^g[i]^-(jk^ki))
    mask = (1<<len(g))-1-(1<<i)-(1<<j)-(1<<k)
    return (mask & ~diff).bit_count()


def check_odd(g, h):
    c, b = counts(g), counts(h)
    x, u = eulerian(c), eulerian(b)
    n = len(x)
    assert counts(x) == c and counts(u) == b
    y = add(x,u)
    q = [r.bit_count()//2 for r in x]
    ell = [r.bit_count()//2+(s&r).bit_count() for s,r in zip(x,y)]
    for i,j in entries(n):
        t = (x[i]>>j)&1
        assert (t*n+2*((x[i]&x[j]).bit_count()+q[i]+q[j])-c[i][j])%4 == 0
        if y[i]>>j&1:
            assert (c[i][j]-b[i][j])%2 == 1
        else:
            a = ((x[i]&y[j]).bit_count()+(x[j]&y[i]).bit_count()
                 +(y[i]&y[j]).bit_count()+ell[i]+ell[j])
            assert (c[i][j]-b[i][j]-2*a)%4 == 0
        p = list(range(n))
        p[i],p[j] = p[j],p[i]
        changed = counts(add(g,graph(n,[(i,j)])))
        w = ((x[i]^x[j]) & ~(1<<i | 1<<j)).bit_count()
        assert distance(c,changed,p) == 2*n-3-w
    for i,j,k in it.combinations(range(n),3):
        z = graph(n,((i,j),(j,k),(k,i)))
        d = counts(add(g,z))
        same = num_all_same(g,i,j,k)
        assert same == num_all_same(x,i,j,k)
        assert distance(c,d) == n + 2*same


def matrix(t):
    return [r ^ ((r.bit_count()&1)<<i) for i,r in enumerate(t)]


def check_even(x,y):
    # Add a vertex with every incident edge positive, giving n vertices.
    N = len(x)
    n = N+1
    lam = n//2%2
    c = counts(x+[0])
    b = counts(y+[0])
    A = matrix(x)
    D = add(x,y)
    assert matrix(y) == add(A,D)
    e = [mv(A,d)^mv(D,a)^mv(D,d)^(lam*d) for d,a in zip(D,A)]
    assert all((e[i]>>i)&1 == 0 and e[i].bit_count()%2 == 0 for i in range(N))
    q = []
    for i in range(N):
        t = D[i].bit_count()//2+(D[i]&A[i]).bit_count()
        q.append(t%2)
        assert (b[i][-1]-c[i][-1]-2*t)%4 == 0
    for i,j in entries(N):
        assert ((e[i]>>j)^(e[j]>>i)) & 1 == 0
        assert (b[i][j]-c[i][j]-2*((e[i]>>j)+q[i]+q[j]))%4 == 0
    if not any(q):
        assert distance(c,b) == sum(a.bit_count() for a in e)//2
        if lam == 0:
            for v in range(0,1<<N,2):
                v |= v.bit_count()&1
                w = mv(D,v)
                u = sum((e[i]>>j)&(v>>i)&(v>>j)&1 for i,j in entries(N))
                assert (w.bit_count()//2+(w&mv(A,v)).bit_count()-u)%2 == 0
        return True
    return False


def main():
    rng = random.Random(370113)
    quick = "--quick" in sys.argv
    def sample(n):
        return graph(n,((i,j) for i,j in entries(n) if rng.randrange(2)))
    for n in (5,7,9,11,13):
        rep = 4 if quick else 30
        for _ in range(rep):
            check_odd(sample(n),sample(n))
        print("odd",n,"tested pairs",rep,"edge swaps",rep*math.comb(n,2),
              "triangle flips",rep*math.comb(n,3))
    for n in (6,8,10,12,14):
        rep = 64 if quick else 1000
        ok = 0
        for _ in range(rep):
            x = sample(n-1)
            d = sample(n-2)
            last = sum((r.bit_count()&1)<<i for i,r in enumerate(d))
            d = [r|(((last>>i)&1)<<(n-2)) for i,r in enumerate(d)] + [last]
            ok += check_even(x,add(x,d))
        print("even",n,"tested pairs",rep,"Q_D(p_i)=0 for all i",ok)
    print("PASS")


if __name__ == "__main__":
    main()
