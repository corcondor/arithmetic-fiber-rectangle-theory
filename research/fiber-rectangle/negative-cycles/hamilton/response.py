"""Exact tests for critical derivatives of the finite transverse-field Ising chain.
Run python -B response.py with chain.py and fixed.py in the same directory.
Only integer, polynomial and rational arithmetic is used in the tests below.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial, gcd, prod

from chain import S, bounds, mode_cos, partitions

if not __debug__:
    raise RuntimeError("Enable assertions")


@lru_cache(None)
def scale(n):
    # 2 n! choose(1/2,n)
    return 2*prod(F(1-2*j, 2) for j in range(n))


@lru_cache(None)
def coeff(n, k):
    assert 0 <= k <= n//2
    q = F(comb(n, 2*k)*prod(range(1, 2*k, 2)),
          prod(3-2*n+2*j for j in range(k)))
    assert q.denominator % 2
    return q


def series_check(N=40):
    # In Q[y][[w]], compute the positive square root of 1+w+y*w^2/4
    # recursively by squaring. The variable y represents csc^2.
    P = [[F(1)]]
    for n in range(1, N+1):
        v = [F(0)]*(n//2+1)
        if n == 1:
            v[0] = 1
        if n == 2:
            v[1] = F(1,4)
        for a in range(1,n):
            for j,x in enumerate(P[a]):
                for k,y in enumerate(P[n-a]):
                    v[j+k] -= x*y
        P.append([F(x,2) for x in v])
        assert all(2*factorial(n)*x == scale(n)*coeff(n,k)
                   for k,x in enumerate(P[n]))
        if n >= 2:
            assert sum(coeff(n,k) for k in range(n//2+1)) == 0
            q = sum(4**k*coeff(n,k) for k in range(n//2+1))
            assert (q.numerator-q.denominator) % 4 == 0
    print("square root series and short rings through order", N)


@lru_cache(None)
def sums(L,k):
    # A_{L,2k-1}. The k=0 case is the sine sum.
    lo = hi = F(0)
    for j in range(1,2*L,2):
        a,b = mode_cos(2*L,abs(L-j))
        assert 0 < a <= b
        u,v = sorted((a**(1-2*k), b**(1-2*k)))
        lo += bounds(u)[0]
        hi += bounds(v)[1]
    return lo,hi


@lru_cache(None)
def deriv(n,L):
    lo = hi = F(int(n==0)*L)
    for k in range(n//2+1):
        a,b = sums(L,k)
        t = -scale(n)*coeff(n,k)
        lo += min(t*a,t*b)
        hi += max(t*a,t*b)
    # Return integers in units 10^-32, rounded outwards.
    return int(lo*S//1), -int((-hi*S)//1)


def lin(n,counts):
    lo = hi = 0
    for j,x in counts.items():
        a,b = deriv(n,j)
        lo += min(a*x,b*x)
        hi += max(a*x,b*x)
    return lo,hi


def second(n,L):
    return lin(n,{L:1,L+1:-2,L+2:1})


def show(label,pair,digits=9):
    a,b = pair
    lo = a*10**digits//S
    hi = -((-b*10**digits)//S)
    assert 0 <= hi-lo <= 1
    print(label, "bounds in units of 1e-"+str(digits), lo,hi)


def sign(pair):
    a,b = pair
    assert a <= b
    if a>0:
        return 1
    if b<0:
        return -1
    raise AssertionError("Unresolved sign")


def sign_tests():
    for n in (2,4,5):
        d = [second(n,L) for L in range(1,26)]
        assert all(sign(w)==(-1 if n in (2,5) else 1) for w in d)
        for L,(a,b) in enumerate(zip(d,d[1:]),1):
            assert sign((b[0]-a[1],b[1]-a[0])) == (
                -1 if n==5 or (n==2 and L==1) else 1)
        if n==2:
            assert d[2][0] > d[0][1]
    print("orders 2, 4, 5 signed second differences 75, adjacent comparisons 72")
    first = []
    for n in range(6,17):
        w = [sign(second(n,L))*(-1)**(n+n//2) for L in range(1,9)]
        assert min(w)==-1 and max(w)==1
        first.append(w.index(-1)+1)
    assert first == [1,1,1,1,2,1,2,2,3,2,1]
    print("first negative normalized curvature, orders 6 to 16", *first)
    for n in range(17,51):
        L = n//2 if n%2 == 0 else (n+1)//3
        # Compare with the straight line through lengths 1 and 2.
        a,b = lin(n,{L:1,2:-(L-1),1:L-2})
        assert sign((a,b))*(-1)**(n+n//2) == -1
    print("opposite direction on the long chord, orders 17 to 50")
    for n in (0,1,2,3,4,5,6):
        show("48 vertices derivative "+str(n),second(n,3))
    for n in (4,5):
        show("extremal step derivative "+str(n),second(n,1))


def distinct_tests():
    total = count = 0
    for T in range(1,31):
        Ps = [Counter(P) for P in partitions(T)]
        total += len(Ps)
        for n in range(17):
            iv = sorted(lin(n,p) for p in Ps)
            assert all(a[1]<b[0] for a,b in zip(iv,iv[1:])), (n,T)
            count += len(iv)
    print("distinct within each total up to 30, partitions",total,
          "orders 0 to 16, intervals",count)


@lru_cache(None)
def cyclotomic(N):
    # Monic division of X^N-1 by the earlier factors.
    q = [-1]+[0]*(N-1)+[1]
    for d in range(1,N):
        if N % d:
            continue
        a = cyclotomic(d)
        out = [0]*(len(q)-len(a)+1)
        for i in reversed(range(len(out))):
            z = q[i+len(a)-1]
            out[i] = z
            for j,x in enumerate(a):
                q[i+j] -= z*x
        assert not any(q)
        q = out
    return tuple(q)


def reduce_poly(v,N):
    q = cyclotomic(N)
    D = len(q)-1
    v = list(v)+[0]*max(0,D-len(v))
    while len(v) > D:
        x = v.pop()
        if x:
            for k in range(D):
                if q[k]:
                    v[len(v)-D+k] -= x*q[k]
    return tuple(v)


def combine(A,B,t=1):
    assert len(A)==len(B)
    return tuple(x+t*y for x,y in zip(A,B))


def multiply(A,B,N):
    v = [0]*(len(A)+len(B)-1)
    for i,x in enumerate(A):
        if x:
            for j,y in enumerate(B):
                if y:
                    v[i+j] += x*y
    return reduce_poly(v,N)


@lru_cache(None)
def csc(L,a):
    # -i times the sum of the odd powers of the phase.
    assert a%2
    v = [0]*(4*L)
    for j in range(1,2*L,2):
        v[(a*j+L)%(4*L)] -= 1
    return reduce_poly(v,4*L)


@lru_cache(None)
def trig(L,k):
    if not k:
        return csc(L,1)
    # Direct summation of odd powers in Q(zeta_{4L}).
    v = [0]*(len(cyclotomic(4*L))-1)
    for a in range(1,2*L,2):
        z = csc(L,a)
        square = multiply(z,z,4*L)
        u = z
        for j in range(k-1):
            u = multiply(u,square,4*L)
        v = combine(v,u)
    return v


def check_fourier():
    cases = 0
    for L in range(1,25):
        counts = Counter({0:1})
        for d in range(1,16):
            new = Counter()
            for a,w in counts.items():
                for j in range(1,2*L,2):
                    new[(a+j)%(4*L)] += w
            counts = new
            if d%2==0:
                continue
            v = [0]*(len(cyclotomic(4*L))-1)
            primitive = Counter()
            for a,w in counts.items():
                v = combine(v,csc(L,a),(-1)**((d-1)//2)*w)
                if L>=2 and gcd(a,4*L)==1:
                    primitive[min(a,(2*L-a)%(4*L))] += w
            assert v==trig(L,(d+1)//2)
            assert all(w%2==0 for w in primitive.values())
            cases += 1
    print("cyclotomic Fourier sums and paired primitive terms", cases)


@lru_cache(None)
def exact_deriv(n,L):
    v = [int(n==0)*L]+[0]*(len(cyclotomic(4*L))-2)
    for k in range(n//2+1):
        v = combine(v,trig(L,k),-scale(n)*coeff(n,k))
    return tuple(v)


def rank(rows):
    piv = {}
    for row in rows:
        v = row
        for k in sorted(piv):
            if v[k]:
                v = combine(v,piv[k],-v[k])
        if any(v):
            i = next(k for k,x in enumerate(v) if x)
            piv[i] = tuple(F(x,v[i]) for x in v)
    return len(piv)


def rank_tests():
    # Several ring lengths in one field, without approximate cosines.
    T = 60
    lengths = [L for L in range(1,T+1) if T%L==0]
    for n in range(17):
        rows = []
        for L in lengths:
            v = [0]*(4*T)
            for j,x in enumerate(exact_deriv(n,L)):
                v[j*(T//L)] = x
            rows.append(reduce_poly(v,4*T))
        assert rank(rows) == len(lengths)-1
        assert rank([(*v,L) for v,L in zip(rows,lengths)])==len(lengths)
        if n>=2:
            assert not any(rows[0]) and rank(rows[1:])==len(rows)-1
        else:
            assert rows[2]==tuple((1+n)*x for x in rows[0])
    print("exact ranks in Q(zeta_240) with and without total, orders 0 to 16",
          "lengths",*lengths)


def spin_charpoly(L):
    # Quotient by rotations and global spin flip. The positive ground
    # vector is in this subspace. Entries are polynomials in E and w=g-1.
    mask = (1<<L)-1
    def rot(s):
        return ((s<<1)&mask) | (s>>(L-1))
    def canon(s):
        r = mask
        for j in range(L):
            r = min(r,s,s^mask)
            s = rot(s)
        return r
    orb = sorted({canon(s) for s in range(1<<L)})
    matrix = []
    for s in orb:
        row = {}
        for t in orb:
            entry = Counter()
            if s==t:
                entry[1,0] = 1
                entry[0,0] -= 2*(s^rot(s)).bit_count()
            for j in range(L):
                if canon(s^(1<<j))==t:
                    entry[0,0] += 1
                    entry[0,1] += 1
            if any(entry.values()):
                row[orb.index(t)] = entry
        matrix.append(row)
    # Expand det(E I-H) by rows, using a mask of occupied columns.
    @lru_cache(None)
    def det(used):
        if used.bit_count()==len(orb):
            return {(0,0):1}
        r = Counter()
        for j,p in matrix[used.bit_count()].items():
            if (used>>j)&1:
                continue
            sgn = (-1)**((used>>(j+1)).bit_count())
            for (i,a),x in p.items():
                for (k,b),y in det(used | (1<<j)).items():
                    r[i+k,a+b] += sgn*x*y
        return {k:v for k,v in r.items() if v}
    return len(orb),det(0)


def exact_spin_tests(K=12):
    dims = []
    for L in range(1,7):
        N = 4*L
        dims.append(0)
        dims[-1],p = spin_charpoly(L)
        zero = reduce_poly([0],N)
        one = reduce_poly([1],N)
        series = [tuple(F(x,factorial(k)) for x in exact_deriv(k,L)) for k in range(K+1)]
        powers = [[one]+[zero]*K]
        for _ in range(dims[-1]):
            col = []
            for j in range(K+1):
                v = zero
                for i in range(j+1):
                    v = combine(v,multiply(series[i],powers[-1][j-i],N))
                col.append(v)
            powers.append(col)
        slope = zero
        for (i,a),x in p.items():
            if not a and i:
                slope = combine(slope,powers[i-1][0],x*i)
        assert any(slope)
        for j in range(K+1):
            v = zero
            for (i,a),x in p.items():
                if j>=a:
                    v = combine(v,powers[i][j-a],x)
            assert not any(v)
    print("spin determinants over exact fields through order",K,"dimensions",*dims)


if __name__ == "__main__":
    series_check()
    sign_tests()
    check_fourier()
    exact_spin_tests()
    rank_tests()
    distinct_tests()
