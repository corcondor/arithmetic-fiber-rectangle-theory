"""Exact checks of rectangle, exchange, and sign identities in profiles.tex.
Python 3.10+, standard library only.
"""
from itertools import combinations, permutations, product
from fractions import Fraction as Q
from math import comb, factorial, prod
from collections import Counter

if not __debug__:
    raise RuntimeError("Run with assertions")


def edge(i,j):
    return (i,j) if i < j else (j,i)


def edges(n):
    return list(combinations(range(n),2))


def tours(n):
    for p in permutations(range(1,n)):
        if p[0] < p[-1]:
            t = (0,)+p+(0,)
            yield frozenset(edge(i,j) for i,j in zip(t,t[1:]))


def panels(n):
    for v in combinations(range(n),4):
        i = v[0]
        for j in v[1:]:
            yield frozenset(edge(x,y) for x in (i,j) for y in v if y not in (i,j))


def rectangle(n):
    E = edges(n)
    N = len(E)
    P = list(panels(n))
    def word(U):
        return sum(1<<E.index(e) for e in U)
    rect = list(map(word,P))
    assert len(set(rect)) == 3*comb(n,4)
    masks = []
    for s in range(1<<(n-1)):
        u = word([e for e in E if ((s>>e[0])^(s>>e[1]))&1])
        masks += [u,((1<<N)-1)^u]
    assert len(set(masks))==1<<n
    # Switch the last vertex to have positive incident signs.
    seen = 0
    maxdist = 0
    for sign in range(1<<comb(n-1,2)):
        v = word([e for i,e in enumerate(edges(n-1)) if sign>>i&1])
        d = min((v^m).bit_count() for m in masks)
        b = sum((v&r).bit_count()&1 for r in rect)
        assert d*len(rect) <= 2*b*N <= 8*d*len(rect)
        maxdist = max(maxdist,d)
        seen += 1
    print("rectangle",n,"normalized",seen,"signings",seen*(1<<(n-1)),"radius",maxdist)


def weights(n):
    E = edges(n)
    p = list(panels(n))
    N = len(E)
    P = [[E.index(e) for e in panel] for panel in p]
    patterns = [tuple(d*t[i]*t[j] for i,j in E)
                for v in product((-1,1),repeat=n-1)
                for t in [(1,)+v] for d in (-1,1)]
    total = 0
    for w in product((-1,0,1),repeat=N):
        defect2 = N-max(sum(s*t for s,t in zip(signs,w)) for signs in patterns)
        deficit = sum(1-prod(w[k] for k in r) for r in P)
        assert defect2*len(p) <= 2*N*deficit <= 8*defect2*len(p)
        total += 1
    print("weights",n,"profiles",total)


def exchange(n):
    # Two positions at circular distance >= 3 in both directions.
    E = edges(n)
    t = tuple(range(n))
    def circle(seq):
        return {edge(i,j) for i,j in zip(seq,seq[1:]+seq[:1])}
    C = circle(t)
    tests = 0
    for a,b in E:
        if min(b-a,n-(b-a)) < 3:
            continue
        y = list(t)
        y[a],y[b] = y[b],y[a]
        R = [{edge(i,j) for i in (a,b) for j in ((x-1)%n,(x+1)%n)}
             for x in (a,b)]
        assert not R[0]&R[1]
        assert (C^circle(y)) == R[0]|R[1]
        tests += 1
    print("exchange",n,"positions",tests)


def parity():
    checks = 0
    for n in range(3,61):
        for r in range(n+1):
            def odd(k):
                return sum(comb(r,i)*comb(n-r,k-i) for i in range(1,k+1,2))
            for k in (2,4,6,8):
                if k < n:
                    assert odd(2)*comb(n,k) <= 2*odd(k)*comb(n,2)
                    checks += 1
    print("replace one label",checks)


def star(n):
    # Uniform over assignments with r negatives at the center.
    # The exact sign mean of a fixed assignment is symmetric in the leaves.
    d = n-1
    C = list(tours(n))
    for r in range(n):
        neg = {(0,i) for i in range(1,r+1)}
        M = Q(sum((-1)**len(T&neg) for T in C),len(C))
        assert M == 1-Q(4*r*(d-r),d*(d-1))
    print("one center",n,"degrees",n)


def fair_second(n):
    # Average over fair signs on one star or on the full graph, plus all
    # assignments with a deterministic negative matching on the other labels.
    E = edges(n)
    T = list(tours(n))
    groups = [set(E),{e for e in E if 0 in e},
              {e for e in E if e[0]%2==e[1]%2},set()]
    checked = 0
    for group in groups:
        G = sorted(group)
        fixed = {e for e in E if e not in group and e[0]+e[1]==n-1}
        x = x2 = total = 0
        for mask in range(1<<len(G)):
            neg = fixed | {e for j,e in enumerate(G) if (mask>>j)&1}
            z = sum((-1)**len(t&neg) for t in T)
            x += z
            x2 += z*z
            total += 1
        def w(A):
            return 0 if A & group else (-1)**len(A&fixed)
        assert x == total*sum(w(t) for t in T)
        assert x2 == total*sum(w(t^u) for t in T for u in T)
        checked += total
    print("signed moments",n,"signings",checked)


def residual(n):
    # Global sign and vertex switches. Check the parity convention and
    # the row bound at all minimizers on every normalized signing of K_n.
    E = edges(n)
    def mask(seq):
        return sum(1<<E.index(e) for e in seq)
    rows = [mask(e for e in E if i in e) for i in range(n)]
    transforms = []
    for v in product((-1,1),repeat=n-1):
        t=(1,)+v
        for d in (-1,1):
            transforms.append((mask(e for e in E if d*t[e[0]]*t[e[1]] < 0),d))
    T = [mask(t) for t in tours(n)]
    def val(word):
        return sum((-1)**(t&word).bit_count() for t in T)
    total=0
    for w in range(1<<comb(n-1,2)):
        a=mask(e for j,e in enumerate(edges(n-1)) if w>>j&1)
        z=val(a)
        best=min((a^b).bit_count() for b,_ in transforms)
        for b,d in transforms:
            v=a^b
            if v.bit_count()!=best:
                continue
            assert all(2*(r&v).bit_count()<=n-1 for r in rows)
            assert val(v)==d**n*z
            total+=1
    print("optimal switches",n,"minimizers",total)


if __name__ == "__main__":
    for n in range(4,8):
        rectangle(n)
    for n in (4,5):
        weights(n)
    for n in range(6,13):
        exchange(n)
    parity()
    for n in range(3,10):
        star(n)
    for n in range(3,7):
        fair_second(n)
        residual(n)
