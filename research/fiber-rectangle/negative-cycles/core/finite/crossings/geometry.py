"""Exact finite checks for geometry.md, independent of external lower bounds."""
from collections import Counter
from functools import cache
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod


def selectors():
    for d in range(1,10):
        @cache
        def path_pm(mask):
            if mask == 0:
                return 1
            j = mask & -mask
            return path_pm(mask^j^(j<<1)) if mask & (j<<1) else 0

        for removed in range(1<<d):
            rem = sum(1<<(2*k) for k in range(d) if removed>>k & 1)
            assert path_pm((1<<(2*d-1))-1-rem) == (removed.bit_count() == 1)
    print("selector path tests, every subset for d=1..9: OK")


def decorated(n):
    w = 2*n-3
    h = n*w
    E = [(i*w+j,i*w+j+1) for i in range(n) for j in range(w-1)]
    ext = {}
    for i,j in combinations(range(n),2):
        e = (i*w+2*(j-1), j*w+2*i)
        E.append(e)
        ext[e] = (i,j)
    deg = Counter(v for e in E for v in e)
    B = E+[(u+h,v+h) for u,v in E]+[(u,u+h) for u in range(h) if deg[u]==2]
    assert len(set(B)) == len(B) and all(u<v for u,v in B)
    assert Counter(v for e in B for v in e) == Counter({i:3 for i in range(2*h)})
    return h,E,ext


def matchings(n, E):
    adj = [[] for _ in range(n)]
    for a,b in E:
        adj[a].append(b)   # Always choose the smallest unmatched vertex.
    def search(mask):
        if not mask:
            yield ()
            return
        a = (mask&-mask).bit_length()-1
        for b in adj[a]:
            if mask>>b&1:
                for rest in search(mask^(1<<a)^(1<<b)):
                    yield ((a,b),)+rest
    return search((1<<n)-1)


def geometry():
    for n in (4,6,8):
        h,E,ext = decorated(n)
        proj = Counter(tuple(sorted(ext[e] for e in M if e in ext)) for M in matchings(h,E))
        base = list(matchings(n,list(combinations(range(n),2))))
        assert proj == Counter(base)
        # Positive rational weights exp(theta)=2,... . Verify the gradient
        # and Hessian covariance by a separate polynomial derivative.
        edges = list(combinations(range(n),2))
        W = {e:2+i%5 for i,e in enumerate(edges)}
        Z = sum(prod(W[e] for e in M) for M in base)
        x = {}
        for e in edges:
            diff = sum(prod(W[j] for j in M if j!=e) for M in base if e in M)
            x[e] = Q(diff*W[e],Z)
        for i in range(n):
            assert sum(x[e] for e in edges if i in e)==1
        for a,b in product(edges,repeat=2):
            der2 = sum(prod(W[e] for e in M if e not in (a,b))
                       for M in base if a in M and b in M and a!=b)
            hess = (a==b)*x[a]+Q(der2*W[a]*W[b],Z)-x[a]*x[b]
            cov = sum((int(a in M)-x[a])*(int(b in M)-x[b])*prod(W[e] for e in M)
                      for M in base)/Z
            assert hess==cov
        print("n",n,"cubic sites",2*h,"single-copy projections",len(proj),"gradient and Hessian OK")


def parity():
    for k in range(1,15):
        seen = set()
        for r in range(1<<(k-1)):
            for b in (0,1):
                y = r^(r<<1)^b
                assert (y.bit_count()&1)==b
                seen.add(y)
        assert seen == set(range(1<<k))
    print("coherent uniform masks k=1..14: OK")
    # Query degree = shortest boundary. Exhaust all free signs on K4 hosts.
    h = 4
    edges = [(1<<a)|(1<<b) for a,b in combinations(range(h),2)]
    checked = 0
    for m in range(1<<len(edges)):
        E = [e for j,e in enumerate(edges) if m>>j & 1]
        dist = {0:0}
        for A in range(1<<len(E)):
            bd = 0
            for j,e in enumerate(E):
                if A>>j&1:
                    bd ^= e
            dist[bd] = min(dist.get(bd,100), A.bit_count())
            for t in range(1<<h):
                val = sum((-1)**((w&(bd^t)).bit_count()) for w in range(1<<h))
                assert val == (1<<h)*(bd==t)
                checked += 1
        for t in range(1<<h):
            if t in dist:
                continue
            assert any(((w&t).bit_count()&1) and all((w&e).bit_count()%2==0 for e in E)
                       for w in range(1<<h))
    print("boundary and target checks",checked)


if __name__ == '__main__':
    selectors()
    geometry()
    parity()
