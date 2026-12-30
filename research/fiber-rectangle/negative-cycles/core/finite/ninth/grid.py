"""Integer and rational checks of grid.md. Standard Python 3.10+, no -O."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import comb, prod


def labels(mask):
    return tuple(i for i in range(mask.bit_length()) if mask & (1 << i))


def index(S):
    return sum(1 << i for i in S)


def evaluate(r, u):
    # Basis elements z_S obey z_S z_T = z_(S xor T) product_(S and T)(u-i).
    @cache
    def scalar(mask):
        return prod(u-i for i in labels(mask))

    def mul(f, g):
        d = {}
        for s, a in f.items():
            for t, b in g.items():
                d[s ^ t] = d.get(s ^ t, 0) + a*b*scalar(s & t)
        return d

    def add(*terms):
        d = {}
        for term in terms:
            for s, a in term.items():
                d[s] = d.get(s, 0) + a
        return {s: a for s, a in d.items() if a}

    def sub(f, g):
        return add(f, {s: -a for s, a in g.items()})

    def gap(i, j):
        return {0: 2*u-i-j, index((i, j)): -2}

    @cache
    def grid(v):
        i, j = v[:2]
        k, l = v[-2:]
        if len(v) == 2:
            return mul(gap(i, l), gap(i, l))
        terms = [mul(sub(gap(a, b), gap(b, c)), grid(v[:h]+v[h+1:]))
                 for h, (a, b, c) in enumerate(zip(v, v[1:], v[2:]), 1)]
        return add(*terms, mul(sub(gap(k, l), gap(i, l)), grid(v[:-1])),
                   mul(sub(gap(i, l), gap(i, j)), grid(v[1:])))
    return grid(tuple(range(r+1)))


def multiply(a, b):
    out = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def interpolate(v):
    # Forward differences at successive integers 0,...,len(v)-1.
    coeff, term = [Q(0)]*len(v), [Q(1)]
    for i in range(len(v)):
        for j, t in enumerate(term):
            coeff[j] += t*v[0]
        v = [b-a for a, b in zip(v, v[1:])]
        term = [t/(i+1) for t in multiply(term, [-i, 1])]
    assert all(z.denominator == 1 for z in coeff)
    while coeff and not coeff[-1]:
        coeff.pop()
    return tuple(map(int, coeff))


def jac(S):
    a, b, c, d = S
    t = Q((a-c)*(b-d), (a-d)*(b-c))
    return 256*(t*t-t+1)**3/(t*t*(t-1)**2)


def pair_j(k, i, j):
    # Quartic double cover with branch points +/-1, +/-sqrt(m).
    m = Q((k-i)*j, i*(k-j))
    return 16*(m*m+14*m+1)**3/(m*(m-1)**4)


def extract(r, S, coeff):
    # x^(2r+2) P_G(A) is a power series. Its x^(3r+1) coefficient is sought.
    n, k, m = 3*r+1, r+1, len(S)//2
    radicand = [1]
    for j in S:
        radicand = multiply(radicand, [1, 2*k-4*j, k*k])
    radicand += [0]*(n+1)
    root = [1]
    for j in range(1, n+1):
        t = radicand[j] - sum(root[i]*root[j-i] for i in range(1, j))
        assert t % 2 == 0
        root.append(t//2)
    assert multiply(root, root)[:n+1] == radicand[:n+1]
    out = [Q(0)]*(n+1)
    for d, c in enumerate(coeff):
        terms = multiply(root, [comb(2*d, j)*k**j for j in range(2*d+1)])
        offset = k-m-d
        assert offset >= 0
        for j in range(n-offset+1):
            out[j+offset] += Q(c*terms[j], 4**(d+m))
    return out


def recurrence(n):
    # The independent interval recurrence from the fourth note.
    g = [0, 1]
    for m in range(2, n+1):
        g.append(-2*m*sum(comb(m-2, i-1)*g[i]*g[m-i]*(i*(m-i)+2*(2*i-m)**2)
                            for i in range(1, m)))
    h = [i**4*g[i] for i in range(1, n+1)]
    out = [None, h[0]]
    for r in range(1, n):
        h = [h[p+1]+4*sum(comb(p, a)*(r+a)*(2*(r+p+1)**2-(p+1-a)**2)
                            *h[a]*g[p+1-a] for a in range(p+1))
             for p in range(n-r)]
        out.append(h[0])
    return out


@cache
def linear(r, j):
    # Coefficients in the labels of half the pair coefficient [s_0 s_j] C_r.
    if r == 2:
        return (-1, 1, 0) if j == 1 else (1, 0, -1)
    n = r+1
    v = [0]*n
    for i, other in ((0, j), (j, 0)):
        for p, sign in (((i+1) % n, 1), ((i-1) % n, -1)):
            if p == other:
                continue
            order = [(p+a) % n for a in range(n) if (p+a) % n != i]
            for l, c in zip(order, linear(r-1, order.index(other))):
                v[l] += sign*c
    return tuple(v)


def check_linear(n):
    for r in range(2, n+1):
        d = 0
        for j in range(1, r+1):
            v = linear(r, j)
            assert sum(v) == 0
            assert v[0] == (-1)**j*comb(r-1, j-1)
            assert v[j] == (-1)**(r-1)*v[0]
            assert sum(v[:j+1])-d == v[0]+v[j]
            d = sum(v[:j+1])
            if r >= 3 and j < r:
                assert sum(i*c for i, c in enumerate(v)) == (-1)**(j+1)*(r+1)*comb(r-2, j-1)
    print("linear formula checked for r from 2 through", n)


def main():
    if not __debug__:
        raise ValueError("Use assertions")
    check_linear(64)
    assert jac((0, 1, 9, 25)).denominator != 1
    assert jac((0, 1, 3, 4)) == Q(1556068, 81)
    # (1,9,25,infinity) has cross-ratio 3/2.
    t = Q(3, 2)
    assert 256*(t*t-t+1)**3/(t*t*(t-1)**2) == Q(21952, 9)
    print("r=4 genus-two quotients, j", Q(21952, 9), jac((0, 1, 9, 25)))
    L = recurrence(6)
    assert L[1:] == [1, -36, 1728, 144000, 35500032, 4090576896]
    assert Q(L[1]*L[3], L[2]**2) == Q(4, 3)
    assert jac((0, 1, 2, 3)) == Q(35152, 9)
    print("L", *L[1:], "ratio", Q(L[1]*L[3], L[2]**2))
    for r in range(1, 7):
        k = r+1
        js = {s: jac(s) for s in combinations(range(k+1), 4)}
        cm = [s for s, j in js.items() if j.denominator == 1]
        assert all(js[s] == 1728 for s in cm)
        if r <= 5:
            assert cm == ([] if r < 5 else [(0, 2, 3, 6), (0, 3, 4, 6)])
        print("r", r, "four-point sets", len(js), "harmonic", cm)
        if r == 4:
            print("all r=4 four-point j", *sorted(set(js.values())))
        for i, j in combinations(range(1, k), 2):
            val = pair_j(k, i, j)
            if r < 5:
                assert val.denominator != 1
            if r == 5 and (i, j) in [(2, 3), (3, 4)]:
                assert val == 287496
                print("x quartic", (i, j), "j", val)
        samples = [evaluate(r, u) for u in range(k+1)]
        check = evaluate(r, -1)
        assert all(s.bit_count() % 2 == 0 for row in samples+[check] for s in row)
        totals = [Q(0)]*(3*r+2)
        parts = {}
        support = []
        for s in range(1 << k):
            if s.bit_count() % 2:
                continue
            S = labels(s)
            coeff = interpolate([row.get(s, 0) for row in samples])
            assert len(coeff) <= k-len(S)//2+1
            assert sum(c*(-1)**j for j, c in enumerate(coeff)) == check.get(s, 0)
            if r >= 3 and len(S) == 2 and S[0] == 0 and S[1] < r:
                j = S[1]
                assert len(coeff) == r
                assert coeff[-1] == (-1)**j*2**(r+2)*(r+1)*comb(r-2, j-1)
            if coeff:
                support.append(s)
            v = extract(r, S, coeff)
            totals = [a+b for a, b in zip(totals, v)]
            parts[S] = v[-1]
            if r == 3 or r == 5 and S in [(2, 3), (3, 4)] or r == 6 and S in cm:
                print("S", S, "ascending", coeff, "contribution", v[-1])
        assert all(index((0, j)) in support and index((j, r)) in support
                   for j in range(1, r))
        assert not any(totals[:-1]) and totals[-1] == L[r]
        if r == 3:
            assert parts[(0, 1, 2, 3)] == 81920
        if r == 5:
            assert (parts[(2, 3)], parts[(3, 4)]) == (1935402480, -32175457296)
        if r == 6:
            assert (parts[(0, 2, 3, 6)], parts[(0, 3, 4, 6)]) == (767699989483648, 645404871593568)
        print("nonzero polynomials", len(support), "of", 1 << r,
              "lower coefficients zero, total", totals[-1])


if __name__ == "__main__":
    main()
