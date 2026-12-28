"""Direct simple cycles, weak compositions, and facet checks for K_{4,n}."""
from itertools import combinations, permutations, product
from functools import lru_cache
from random import Random
from k4 import V, counts, vectors, dot, hull, transform, point, special, det
if not __debug__:
    raise RuntimeError("Run without -O")


@lru_cache(None)
def cycles(n,d):
    # The least row vertex starts the walk. Increasing first/last column index
    # fixes orientation uniquely.
    z=[]
    for rows in combinations(range(4),d):
        for p in permutations(rows[1:]):
            r = (rows[0],)+p
            for c in permutations(range(n),d):
                if c[0] < c[-1]:
                    z.append(tuple((c[i],r[i],r[(i+1)%d]) for i in range(d)))
    return tuple(z)


def direct(types):
    col=[(1,)+tuple((1 if t<4 else -1)*i for i in V[t%4]) for t in types]
    def negative(cyc):
        a=1
        for j,u,v in cyc:
            a*=col[j][u]*col[j][v]
        return a<0
    return tuple(sum(negative(c) for c in cycles(len(types),d)) for d in (2,3,4))


def weak(n,k):
    if k==1:
        yield (n,)
    else:
        for j in range(n+1):
            for rest in weak(n-j,k-1):
                yield (j,)+rest


def test():
    for n in range(1,5):
        for cols in product(range(8), repeat=n):
            a=tuple(cols.count(i) for i in range(8))
            assert direct(cols)==counts(a[:4],a[4:])
        print("direct simple cycles", n, "all",8**n, "ordered column strings OK")
    rnd=Random(3551)
    for n in (5,6,7,8):
        for _ in range(32):
            cols=[rnd.randrange(8) for _ in range(n)]
            a=tuple(cols.count(i) for i in range(8))
            assert direct(cols)==counts(a[:4],a[4:])
    print("direct simple cycles: 128 additional cases OK")
    print("n  vectors  vertices  facets")
    for n in range(1,25):
        v=vectors(n)
        if n<=14:
            assert set(v)=={counts(a[:4],a[4:]) for a in weak(n,8)}
        assert all(counts(*w)==a for a,w in v.items())
        if n<4:
            print(n,len(v),"- -")
            continue
        h,f=hull(n)
        assert set(h)<=set(v)
        assert all(counts(*w)==a for a,w in h.items())
        assert all(dot(z,a)<=d for a in v for z,d in f)
        # Integer supporting planes of the cone.
        O,P,Q,R,S,T=(point(*w) for w in special(n).values())
        for a in v:
            u=transform(a,n)
            c,d,z=u
            assert 0<=d and d*S[0]<=c*S[1]
            assert det(Q,R,u)<=0 and det(R,S,u)<=0
            assert z*T[1]>=d*T[2]
        # Euler characteristic and incidence as a separate combinatorial test.
        incidences = sum(dot(z,a)==d for a in h for z,d in f)
        assert incidences==2*(len(h)+len(f)-2)
        print(n,len(v),len(h),len(f))
    print("All tests OK")


if __name__=="__main__":
    test()
