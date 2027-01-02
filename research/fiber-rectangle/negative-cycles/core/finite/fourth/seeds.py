"""Integral gap polynomials and leading symbols. Python 3.10+, SymPy.
No numerical approximation is used. Read fourth.pdf for the conventions.
"""
from collections import defaultdict
from fractions import Fraction
from functools import cache
from math import comb
import sympy as sp

X = sp.symbols('x0:5')


def exceptional(y):
    """Brown (8.5), sign chosen for coefficient y3*y4**7 = +1."""
    out = 0
    for i in range(5):
        a, b, c, d, e = y[i:] + y[:i]
        u, v = e-d, c-b
        out += u*v*(v*v-u*u)**3
        u, v = c-d, e-d
        out -= (a-b)*u*v*(u-v)**2*(u+v)**3
    return out


def terms(poly, n):
    return tuple((h, int(b)) for h, b in sp.Poly(poly, *X[:n], domain=sp.ZZ).terms())


def gap_polynomials():
    y = [0, *X[:4]]
    reduced = dict(terms(exceptional(y), 4))
    assert len(reduced) == 118 and reduced[0,0,1,7] == 1
    y = [sum(X[:i]) for i in range(5)]
    return {'A': (((2,), 1),), 'B': (((4,), 1),),
            'E': terms(exceptional(y), 4)}


def companion(P):
    n = len(P[0][0])
    xs = X[:n+1]

    def shift(v):
        return sum(c*sp.prod(z**a for z, a in zip(v, h)) for h, c in P)
    q, rem = sp.div(shift(xs)-shift(xs[1:]), sum(xs), *xs, domain=sp.ZZ)
    assert not rem
    return terms(q, n+1)


def dynkin(P):
    """Weighted left bracketing. Degree 7 is invertible for the length-5 seed."""
    n = len(P[0][0])
    degree = sum(P[0][0])
    for h, c in P:
        if n == 5:
            yield h, Fraction(c*h[0], degree)
        else:
            yield h, Fraction(c, n)


def verify_lie(P):
    # Re-expand every left-normed bracket in the associative algebra.
    answer = defaultdict(Fraction)
    for powers, c in dynkin(P):
        words = {(powers[0],): c}
        for t in powers[1:]:
            new = defaultdict(Fraction)
            for m, v in words.items():
                new[m+(t,)] += v
                new[(t,)+m] -= v
            words = new
        for m, v in words.items():
            answer[m] += v
    assert {m: v for m, v in answer.items() if v} == dict(P)


def jet(P, j=None, extra=0):
    """Value at the unit input, or its first variation of frequency j."""
    n = len(P[0][0])
    ans = Fraction()
    for h, c in dynkin(P):
        for slot in range(n) if j is not None else [-1]:
            u = 1 if slot != 0 else j
            q = h[0]-4+(extra if slot == 0 else 0)
            v = c*u**h[0]
            for i, l in enumerate(h[1:], 1):
                t = j if i == slot else 1
                e = l-4+(extra if i == slot else 0)
                v *= t**l*(u*e-t*q)
                q += e+2
                u += t
            ans += v
    return ans


def convolve(a, b, deg_a, deg_b, off_a, off_b):
    """Poisson bracket of two exponential series in the A-flow time."""
    out = []
    for m in range(len(a)):
        out.append(sum(comb(m, i)*a[i]*b[m-i] *
                       ((i+off_a)*deg_b-(m-i+off_b)*deg_a)
                       for i in range(m+1)))
    return out


def along_A(P, stop):
    """Evaluate D_A^j P at the unit input and then iterate ad_A.

    The flow uses symbols scaled by 2**(1-depth). There are no modular
    reductions here. Applies to B (excess 2) and E (excess 0).
    """
    from intervals import leading
    r = len(P[0][0])
    e = sum(P[0][0])-2*r
    size = stop-r+1
    g = leading(size)
    assert all(g[i] % (2**(i-1)) == 0 for i in range(1, size+1))
    u = [g[i+1]//(2**i) for i in range(size)]

    @cache
    def evaluate(h):
        d = h[-1]
        v = [(i+1)**d*x for i, x in enumerate(u)]
        if len(h) == 1:
            return v
        left = h[:-1]
        return convolve(evaluate(left), v, sum(left)-2*len(left)-2,
                        d-4, len(left), 1)
    row = [Fraction() for _ in u]
    for h, c in dynkin(P):
        for i, x in enumerate(evaluate(h)):
            row[i] += c*x
    assert all(v.denominator == 1 for v in row)
    row = list(map(int, row))
    for n in range(r, stop+1):
        yield n, row[0]
        nxt = []
        for k in range(stop-n):
            s = row[k+1]
            for i in range(k+1):
                m, j = n+i, k-i+1
                s += comb(k, i)*row[i]*u[k-i]*(
                    2*m*(2*(m+j)**2-j*j)+(e-2)*j*((m+j)**2-j*j))
            nxt.append(s)
        row = nxt


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    from intervals import lie
    seeds = gap_polynomials()
    for label, F in seeds.items():
        K = companion(F)
        verify_lie(F)
        verify_lie(K)
        print(label, 'terms', len(F), len(K), 'leading symbols', jet(F), jet(K))
    E = seeds['E']
    K = companion(E)
    assert jet(E) == -3440 and jet(K) == 9632
    print('weight 12 pairing on C_N at h=16:', -Fraction(48*14, 5)*8*jet(E))
    for s in (2, 3, 4):
        u, v = jet(E, s+1, 2), jet(K, s+1, 2)
        assert u.denominator == v.denominator == 1
        print('s', s, 'variations', u, v, 'mod 7', u % 7, v % 7,
              'multipliers mod 7', (4*s*u-2*s*jet(E)) % 7, (4*s*v) % 7)
    assert [jet(E, j, 2) % 7 for j in (3,4,5)] == [2,4,6]
    assert jet(K, 3, 2) % 7 == 1
    assert [(r, x*2**(r-1)) for r, x in along_A(seeds['B'], 32)] == [
        (r, x) for r, x, _ in lie(32)]
    print('B, two recursions agree through depth 32')
    print('E, depth, h, exact scaled evaluation for iterated ad_A')
    results = dict(along_A(E, 32))
    for n, v in results.items():
        print(n, 4*n, v)
        assert v
    assert all(results[n] for n in (4, 9, 14, 19, 24))
    assert [results[n] % 101 for n in (4, 9, 14, 19, 24)] == [95, 82, 73, 47, 59]

