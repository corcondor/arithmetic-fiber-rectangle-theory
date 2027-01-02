"""Exact finite checks for E.32.  Run with Python 3.10 or newer.

Does not try to verify an asymptotic estimate by fitting small-n counts.
"""
from collections import Counter
from fractions import Fraction as Rat
from itertools import combinations, product
from math import gcd, prod
from pathlib import Path
from random import Random
import sys

if not __debug__:
    raise RuntimeError("enable assertions")

DATA = Path(__file__).resolve().parents[1] / "results"


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def cross(u, v):
    a, b, c = u
    x, y, z = v
    return b*z-c*y, c*x-a*z, a*y-b*x


def primitive(u):
    k = gcd(*u)
    assert k > 0
    return tuple(a//k for a in u)


def det(u, v, w):
    return dot(cross(u, v), w)


def hadamard(u, v):
    return tuple(a*b for a, b in zip(u, v))


def pencil(quick):
    # Fixed s and b, translate q by multiples of a. Check the reconstruction
    # for BOTH signs of the same primitive direction and every small D.
    count = Counter()
    dp = range(-10, 11) if quick else range(-48, 49)
    rng = range(-2, 3) if quick else range(-7, 8)
    vt = range(-2, 3) if quick else range(-4, 5)
    for s in ((1, 3, 2), (-3, 1, 2), (4, -6, 8), (5, 1, -4), (4, -2, 6)):
        a = primitive(s)
        for q0 in ((-1, 2, 1), (0, 2, -2), (1, 0, 3), (0, 4, 2), (2, -1, 4)):
            w = cross(a, q0)
            if not all(w):
                continue
            b = primitive(w)
            if not det((1, 1, 1), hadamard(s, s), hadamard(s, q0)):
                continue
            unique = {}
            for j in rng:
                q = tuple(x+j*y for x, y in zip(q0, a))
                assert cross(a, q) == w
                c = tuple(2*x*y for x, y in zip(s, q))
                assert len(set(c)) > 1
                residues = {}
                for D in dp:
                    if -D in c:
                        continue
                    h = tuple(z*(D+y) for z, y in zip(b, c))
                    g = gcd(*h)
                    u = primitive(h)
                    for v in (u, tuple(-t for t in u)):
                        assert v not in unique
                        unique[v] = (j, D)
                    for i, k in combinations(range(3), 2):
                        assert b[i]*b[k]*(c[i]-c[k]) % g == 0
                    assert residues.setdefault(g, D % g) == D % g
                    count["normals"] += 1
                    count["gcd above one"] += (g > 1)
                    count["two equal c"] += len(set(c)) == 2
                # Compare a direct scan of integer directions to a scan with
                # the third coordinate reconstructed by the divisor test.
                direct, via_divisor = set(), set()
                for t in product(vt, repeat=3):
                    z = dot(b, t)
                    if not z or gcd(*t) != 1:
                        continue
                    D, rem = divmod(-dot(hadamard(b, c), t), z)
                    if rem or -D in c:
                        continue
                    h = tuple(v*(D+y) for v, y in zip(b, c))
                    assert dot(h, t) == 0
                    assert dot(w, t) == det(a, q, t) != 0
                    direct.add((t, D))
                    if D in dp:
                        assert unique[primitive(h)] == (j, D)
                for y, z in product(vt, repeat=2):
                    v = b[1]*(c[1]-c[0])*y + b[2]*(c[2]-c[0])*z
                    if not v:
                        continue
                    limit = max(vt)*sum(map(abs, b))
                    for f in range(-limit, limit+1):
                        if f == 0 or v % f:
                            continue
                        x, rem = divmod(f-b[1]*y-b[2]*z, b[0])
                        if rem or x not in vt or gcd(x, y, z) != 1:
                            continue
                        D = -v//f - c[0]
                        if -D not in c:
                            via_divisor.add(((x, y, z), D))
                assert via_divisor == direct
                count["directions"] += len(direct)
                count["translations"] += 1
    assert all(count[k] for k in ("directions", "two equal c", "gcd above one"))
    print("pencil", sorted(count.items()))


def lines(runs):
    # Construct X(t),Y(t),s(t) from the actual projection formula on a
    # two-dimensional plane. Check its restriction in a random direction.
    rnd = Random(37166)
    def centred():
        x, y = rnd.randint(-4, 4), rnd.randint(-4, 4)
        return x, y, -x-y

    def mix(x, y, a, b):
        return tuple(a*p+b*q for p, q in zip(x, y))

    bins = Counter()
    for _ in range(runs):
        X, Y, P, R = (centred() for _ in range(4))
        U1, V1, U2, V2 = (centred() for _ in range(4))
        a, b = rnd.choice(((1, 0), (1, -1), (2, 3), (0, 1)))
        U, V = mix(U1, U2, a, b), mix(V1, V2, a, b)
        if _ % 7 == 0:
            V = tuple(reversed(U))
        alpha, d, c = rnd.randint(-6, 6), Rat(rnd.choice((-5, -2, 1, 3)), 3), Rat(rnd.randint(-8, 8), 7)
        def sp(x, y):
            return (alpha + 2*(dot(P, y)-dot(R, x)) + dot(x, x)-dot(y, y))/(24*d)
        s0 = sp(X, Y)
        l = (dot(P, V)-dot(R, U)+dot(X, U)-dot(Y, V))/(12*d)
        Q = (dot(U, U)-dot(V, V))/(24*d)
        e = tuple((s0+x)/3 for x in X) + tuple((s0-d+y)/3 for y in Y)
        L = tuple((l+u)/3 for u in U+V)
        assert sum(L[:3]) == sum(L[3:])
        assert dot(L[:3], L[:3])-dot(L[3:], L[3:]) == (24*d*Q)/9
        def second(v, z):
            return sum(v[i]*z[(i+1)%3]*z[(i+2)%3] +
                       (Q/3)*v[(i+1)%3]*v[(i+2)%3] for i in range(3))
        v2 = second(e[:3], L[:3])-second(e[3:], L[3:])
        v4 = -d*Q**2/3
        pol = {}
        for t in (0, 1, -1, 3, -3, 11, -11):
            x, y = mix(X, U, 1, t), mix(Y, V, 1, t)
            s = sp(x, y)
            assert s == s0+l*t+Q*t*t
            values = tuple(h+k*t+Q*t*t/3 for h, k in zip(e, L))
            A, B = prod(values[:3]), prod(values[3:])
            assert 27*A == s**3-s*dot(x, x)/2+prod(x)
            assert 27*B == (s-d)**3-(s-d)*dot(y, y)/2+prod(y)
            F = (A-B)**2-2*c*c*(A+B)+c**4
            assert F == (A-B+c*c)**2-4*c*c*A == (B-A+c*c)**2-4*c*c*B
            pol[t] = A-B
            bins["evaluations"] += 1
            bins["negative product"] += A < 0 or B < 0
        for t in (1, 3, 11):
            assert pol[t]+pol[-t]-2*pol[0] == 2*(v2*t*t+v4*t**4)
        bins["zero Q"] += not Q
    print("lines", sorted(bins.items()))


def exponents():
    # Verify inequalities at their rational extrema, independent of plotting.
    c, xi, h, k, v = Rat(1, 64), Rat(9, 64), Rat(9, 32), Rat(5, 8), Rat(1, 8)
    assert h/2 == xi and 2*h < k and h+k < 1 and 3*v == 1-k
    assert 4*h+Rat(1, 2) == 1+k and 3*h < 1 and k-v == Rat(1, 2)
    assert 5+Rat(13, 16) < (5+7-h)/2 == 6-xi
    for r, g0, g1 in ((29*c, 0, 6*c), (Rat(23, 50), 6*c, xi)):
        heavy = 6-max(3+(1-r)*Rat(27, 5), 4+(1-r)*3, 5+(1-r))
        assert heavy == (27*r-12)/5 >= 2*r-1+xi
        # Orient the larger weight first. Check all corners for the
        # positive parts in rho. For fixed gamma this function is convex
        # in bp and bq; for a fixed corner it is convex in gamma.
        for g in (g0, g1):
            for bp, bq in product((0, xi-g), repeat=2):
                x = bp+bq+g+2*r-1
                assert 4*max(0, x) <= 2*r
                if r == Rat(23, 50):
                    assert x < r/3
                rho = r+max(0, x)+max(0, x-r/3)
                assert rho-bp/2-bq <= 1-4*xi+min(heavy, max(2*r-1+xi, g))
    r, T, omega = 29*c, Rat(9, 256), Rat(41, 128)
    assert 2*3*c+2*r == 1 and r > 3*xi
    assert 15*r/8+Rat(3, 16)*3*c == Rat(879, 1024) < 1-xi
    assert r-1+4*xi == c and (r-omega)/8 == Rat(17, 1024) > c
    assert omega > 2*c+8*T and T > 2*c and omega > 4*c
    assert 2*r-1+xi == 3*c
    print("exponents", "saving", xi, "plane margin", 1-xi-15*r/8-Rat(3, 16)*3*c,
          "line margin", (r-omega)/8-c)
    # Check all dyadic exponents in 1/32 steps, including L < 1.
    cnt = 0
    for S, K, L in product(range(10), range(21), range(-9, 21)):
        J, M = max(0, 9-L, K-L), min(0, max(L, S)-K)
        A = min(0, S-L)
        assert 32+A-S >= 12
        assert A+M <= S-K and max(0, K-L) <= J
        assert L+min(9, max(0, 18-L))+min(0, max(L, 9)-K)+J <= 20
        assert 3*S+A+M+max(K+16, 2*K-S) <= 32+20
        cnt += 1
    print("scale checks", cnt)


def near(stop):
    db = {}
    for row in (DATA/"near_energy.txt").read_text(encoding="utf8").splitlines()[1:]:
        n, size, images, cells, total, high, energy, full = row.split()
        db[int(n)] = tuple(map(int, (size, images, cells, total, high, energy)))
    for n in range(1, stop+1):
        a = Counter((dot(v, v), prod(v)) for v in product(range(-n, n+1), repeat=3))
        m = Counter()
        for (s, p), u in a.items():
            for (t, q), v in a.items():
                if abs(s-t) <= 3*n:
                    m[s-t, p-q] += u*v
        v = [k for (d, c), k in m.items() if d and c]
        assert (sum(a.values()), len(a), len(v), sum(v), max(v), dot(v, v)) == db[n]
        assert sum(m.values()) >= sum(v) and m[0, 0] == sum(u*u for u in a.values())
        print("short n", n, "nonzero", dot(v, v), "including axes", sum(u*u for u in m.values()))


if __name__ == "__main__":
    quick = "--quick" in sys.argv
    exponents()
    pencil(quick)
    lines(40 if quick else 750)
    near(4 if quick else 11)
    print("PASS")
