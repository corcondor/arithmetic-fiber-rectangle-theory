"""Circle, sphere and product-zero fibres in K_{4,n} and K_{3,n}.

Column injections are counted with a separate subset recursion. The optional
longer tests use primes with norm forms and exhaust a small three-square box.
"""
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product
from math import prod, isqrt, comb
from argparse import ArgumentParser
from bipartite import group, actual_columns, three, inverse
from k4 import V, counts, moments, four

if not __debug__:
    raise RuntimeError("Keep assertions enabled")

COLS = actual_columns(4)[0]
A4 = tuple(group(4))
COL_INDEX = [COLS.index((1,)+tuple(j*x for x in v)) for j in (1,-1) for v in V]


def orbit(x, y):
    a = [0]*8
    for idx, h in zip(COL_INDEX, x+y):
        a[idx] = h
    return min(tuple(a[i] for i in act) for act in A4)


def cycles(x,y):
    """Enumerate all cyclic row orders; insert concrete columns once each."""
    col = [COLS[i] for i,v in zip(COL_INDEX,x+y) for _ in range(v)]
    out = []
    for k in range(2, 5):
        neg = 0
        for rows in combinations(range(4),k):
            for seq in permutations(rows[1:]):
                r = (rows[0],)+seq
                dp = [[0,0] for _ in range(1 << k)]
                dp[0][0] = 1
                for c in col:
                    parity = [int(c[i]!=c[j]) for i,j in zip(r,r[1:]+r[:1])]
                    for mask in range((1<<k)-2,-1,-1):
                        for j,p in enumerate(parity):
                            if mask & (1<<j):
                                continue
                            tgt = dp[mask | (1<<j)]
                            tgt[p] += dp[mask][0]
                            tgt[1-p] += dp[mask][1]
                assert sum(dp[-1]) == comb(len(col), k)*prod(range(1, k+1))
                neg += dp[-1][1]
        assert neg%2 == 0
        out.append(neg//2)
    return tuple(out)


def reps(m):
    # a+b+c=0, (a^2+b^2+c^2)/2=m. Enumerate orbits by permutations.
    v = set()
    U = isqrt(4*m//3)
    for a in range(-U,U+1):
        d = 4*m-3*a*a
        z = isqrt(d)
        if z*z == d and (z-a)%2 == 0:
            b = (z-a)//2
            v.add(tuple(sorted((a,b,-a-b))))
    return sorted(v)


def columns(p,q,k,t):
    return ((p,)+tuple(p+a for a in t), (q+k,)+tuple(q-a for a in t))


def circle_examples(quick):
    m = 1
    for i,prime in enumerate((7,13,19,31,37,43),1):
        m *= prime
        got = reps(m)
        assert len(got) == 2**i
        b = max(max(map(abs,t)) for t in got)
        for k in (1,2,3,4):
            n = 8*b+k
            sig,profiles,ps = set(),set(),set()
            for t in got:
                x,y = columns(b,b,k,t)
                assert sum(x+y) == n and min(x+y) >= 0
                profiles.add(orbit(x,y))
                ps.add(tuple(sorted([four(x)[1], four(y)[1]])))
                h = sum(x)-sum(y)
                assert moments(x,y) == (16*m+3*k*k,k**3-4*k*m,
                                        3*(k*k+h)**2-16*k*k*m)
                z = counts(x,y)
                sig.add(z)
                if i <= (2 if quick else 3):
                    assert cycles(x,y) == z
                if m == 91 and k == 1:
                    print("n=89",x,y,tuple(sorted([four(x)[1],four(y)[1]])))
            assert len(profiles) == len(ps) == len(got) and len(sig)==1
            print("columns norm classes splits vector",n,m,len(got),len(ps),sig.pop())


def eisenstein(m):
    v = 1
    p = 2
    while p*p <= m:
        e = 0
        while m%p == 0:
            e += 1
            m //= p
        if e and p%3 == 1:
            v *= e+1
        if e%2 and p%3 == 2:
            return 0
        p += 1
    if m%3 == 2:
        return 0
    return 6*v*(2 if m>1 and m%3 == 1 else 1)


def grid(M=1500):
    U = isqrt(4*M//3)
    dist = Counter()
    for u,v in product(range(-U,U+1), repeat=2):
        m = u*u-u*v+v*v
        if 1 <= m <= M:
            dist[m,(u+v)%3] += 1
    for m in range(1,M+1):
        w = eisenstein(m)
        for r in range(3):
            assert dist[m,r] == (w//(2 if r else 1) if m%3 == r*r%3 else 0)
    print("Sum congruence and Eisenstein representation counts",M)


def offset_test(R=8):
    groups = {}
    for k in (101,102,103,104):
        p,q = 61,72
        for t in combinations_with_replacement(range(-R,R+1), 3):
            a,b,c=t
            s = a+b+c
            m = (a-c)**2-(a-c)*(b-c)+(b-c)**2
            x,y=columns(p,q,k,t)
            A,B,W = moments(x,y)
            T = -s
            assert 4*B == k*(7*k*k-6*k*T+2*T*T-A)
            assert 3*sum(z*z for z in t)-s*s == 2*m
            sig = k,s,m
            val,ps = groups.setdefault(sig, ((A,B,W),set()))
            assert val == (A,B,W)
            a1,b1 = sorted([four(x)[1],four(y)[1]])
            assert a1 < b1 and a1 not in ps
            ps.add(a1)
    print("Equal circles and distinct product splits",len(groups),
          "triples", sum(len(x) for v,x in groups.values()))


def crt():
    for p in (3,5,7,11,13,17,19,23,29,31,37,41,43,47):
        sq = [x*x%p for x in range(p)]
        assert sum((a+b+c+1)%p==0 for a,b,c in product(sq, repeat=3)) == p*p+p
    for N in (20,50,100,200):
        box=Counter(x*x+y*y+z*z for z in range(N+1)
                    for y in range(z+1) for x in range(y+1))
        print('sphere box norm multiplicity',N,*box.most_common(1)[0])
    print("Spheres mod all odd primes below 50 checked")


def gaussian():
    vals={(1,0)}
    m=1
    for i,(a,b) in enumerate(((2,1),(3,2),(4,1),(5,2),(6,1),(5,4),(7,2)),1):
        m *= a*a+b*b
        vals={(a*x-w*b*y,a*y+w*b*x) for x,y in vals for w in (-1,1)}
        assert len(vals)==1<<i
        for e in (2,4):
            n = 4*(isqrt(2*e*e*m)//4+1)+e%4
            col=[inverse(n,(e*x,e*y,0)) for x,y in vals]
            assert len({tuple(sorted(v)) for v in col})==1<<(i-1)
            assert len({three(v) for v in col})==1
    print("Even three-row examples checked up to",len(vals)//2,"classes")


if __name__ == "__main__":
    opts = ArgumentParser()
    opts.add_argument("--quick",action="store_true")
    k = opts.parse_args()
    circle_examples(k.quick)
    grid(2000 if k.quick else 100000)
    offset_test(8 if k.quick else 22)
    gaussian()
    crt()
    print("PASS")
