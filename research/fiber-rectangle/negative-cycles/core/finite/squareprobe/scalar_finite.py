"""Positive scalar measure increments before projection, exact arithmetic.

Exercise the h=6 finite identity on all tables and all balanced spin
configurations. Also test a genuine 14-row binomial with six mask columns
conditionally on the positions. This is not a finite-size proof of (2).
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import comb, prod
from cone_check import masks

if not __debug__:
    raise RuntimeError("Assertions are required.")


def signs(n):
    return list(product((-1, 1), repeat=n))


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def minus(n, j):
    return (-1,)*j+(1,)*(n-j)


def kraw(h, i, j):
    return sum((-1)**a*comb(j, a)*comb(h-j, i-a) for a in range(i+1))


def powers(h, l):
    # Laurent coefficients of (sinh z)^(2l) (cosh z)^(h-2l).
    return [(h-2*j, Q(kraw(h, j, 2*l), 2**h)) for j in range(h+1)]


def path_model(h, N):
    spins = masks(h)
    cube = [w for w in signs(h) if prod(w) == -1]
    ambient = [dot(spins[0], w) for w in cube]+[0]
    assert all(sorted(ambient) == sorted([dot(s, w) for w in cube]+[0])
               for s in spins)
    qs = tuple(range(-h, h+1, 2))

    @cache
    def paths(rem):
        n = sum(rem)
        if not n:
            return Q(1)
        j = N-n
        v = sum(k*paths(rem[:i]+(k-1,)+rem[i+1:])
                for i, k in enumerate(rem) if k)/n
        if j == 0:
            return v
        t = j*n
        gap = t-dot(qs, rem)
        assert gap > 0
        return v*t/gap

    @cache
    def entry(extra):
        q = ambient+[a for i in extra for a in (i, -i)]
        assert len(q) == N and sum(q) == 0
        return paths(tuple(q.count(a) for a in qs))

    def value(*args):
        return entry(tuple(sorted(map(abs, args))))
    return value, paths


def all_spin_test():
    h, N, d = 6, 37, 3
    value, paths = path_model(h, N)
    rows, spins = signs(h), masks(h)
    delta = Q(1, 8)
    # n=2. One balanced mask row is (v_i, -v_i). H_f is
    # v_1 v_2, as f=Y_1^2. Shuffle the four active rows.
    W, density = {}, {}
    for v in rows:
        W[v] = [(-1)**l*Q(kraw(h, 2*l, v.count(-1)), comb(d, l))
                for l in range(d+1)]
        density[v] = delta**2*sum(prod(I) for I in combinations(v, h-2))/comb(h, 2)
        assert 1+density[v] > 0
    assert sum(density.values()) == 0
    # On every set of <=h-3 rows the increment has zero marginal.
    for I in combinations(range(h), h-3):
        acc = Counter()
        for v in rows:
            acc[tuple(v[i] for i in I)] += density[v]
        assert not any(acc.values())
    original = [Q(0)]*(d+1)
    difference = [Q(0)]*(d+1)
    for w, v in product(rows, repeat=2):
        gamma = sum(value(dot(s, w), dot(s, v)) for s in spins)/len(spins)
        for l, weight in enumerate(W[w]):
            original[l] += weight*gamma/2**(2*h)
            difference[l] += weight*gamma*density[v]/2**(2*h)
    for l in range(d+1):
        predicted = delta**2/(h-1)*sum(
            a*b*value(q, r) for q, a in powers(h, l) for r, b in powers(h, d-1))
        assert predicted == difference[l] > 0 and original[l] > 0
    for seq in (original, difference):
        assert all(seq[j] > seq[j+1] for j in range(d))
        assert all(seq[j]*seq[j+2] > seq[j+1]**2 for j in range(d-1))
    print("N", N, "tables", len(rows)**2, "balanced", len(spins),
          "states", paths.cache_info().currsize)
    print("positive one-pair increments and shifted minors", *range(d+1))
    print("first scalar increment", difference[1])
    paths.cache_clear()


def fixed_background():
    h, N, d = 4, 15, 2
    value, paths = path_model(h, N)
    spins = masks(h)
    rows = signs(h)
    for q in (0, 1, 2):
        for l in range(d+1):
            lhs = Q(0)
            for j in range(q+1):
                # j single-minus pairs, 2-j constant pairs.
                v = minus(h, 1)
                for w in rows:
                    weight = (-1)**l*Q(kraw(h, 2*l, w.count(-1)), comb(d, l))
                    z = sum(value(dot(s, w), *([dot(s, v)]*j+[0]*(2-j)))
                            for s in spins)/len(spins)
                    lhs += (-1)**(q-j)*comb(q, j)*weight*z/2**h
            rhs = Q(0)
            for i, z in powers(h, l):
                for tail in product(powers(2, 1), repeat=q):
                    rhs += 2**q*z*prod(v for _, v in tail)*value(
                        i, *(r for r, _ in tail), *([0]*(2-q)))
            assert lhs == rhs > 0
    print("N", N, "background differences", 9, "positive")
    paths.cache_clear()


def conditional():
    h, n = 14, 6
    # Use the first line of the plus law in scalar14.txt.
    # The exponential factors per coordinate are rational.
    sample = [Q(i+2, i+1) for i in range(n)]
    rlist = masks(n)
    cond = []
    for i in range(n-1):
        z = Q(0)
        for r in rlist:
            u = prod(x**a for x, a in zip(sample, r))
            z += Q(n-1, n)*(r[i]-r[-1])*(u-1/u)/2
        cond.append(z/len(rlist))
    a, b = cond[:2]
    f = a**3*b**3-a*b**5
    assert f != 0
    assert sum(prod(t) for t in combinations(minus(h, h//2), h-2)) == h//2
    for spin in (-1, 1):
        c = []
        for i in (0, 1):
            c.append(sum(Q(n-1, n)*(r[i]-r[-1])*prod(
                v**(-spin*u) for u, v in zip(r, sample)) for r in rlist)/len(rlist))
        assert c == [-spin*a, -spin*b]
    print("14-row conditional square, six columns, positive")


if __name__ == "__main__":
    all_spin_test()
    fixed_background()
    conditional()
    print("PASS")
