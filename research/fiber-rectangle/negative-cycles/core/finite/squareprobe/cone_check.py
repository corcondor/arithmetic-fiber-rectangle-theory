"""A finite, exact sign switch independent of the cut coefficients.

Test the formulas in universal.md by keeping a separate formal entry for
every exponent pattern. Expand the proposed mixture as a polynomial, not
using the values of the single bracket. Python 3.10+, standard library.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import comb, factorial, prod

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")


def compositions(n, k):
    if k == 1:
        yield (n,)
        return
    for a in range(n+1):
        for tail in compositions(n-a, k-1):
            yield (a,)+tail


def shifted(h, k):
    """Take Y_i=X_i-X_k, omitting X_k. Taylor reconstruction at all ones."""
    S, u = k-1, h-2*k
    p = Counter()
    for i in range(u+1):
        inv = sum(Q((j+1)*k**j, S**(j+2)) for j in range(u-i+1))
        scale = (-k)**i*comb(h, i)*inv
        for r in compositions(h-i, k-1):
            a = r+(1,)*i+(0,)*(u-i)
            p[a] += scale*(factorial(h-i)//prod(map(factorial, r)))
    return p


def actual_moment(y, k):
    """Expand every Y_i=X_i-X_k. Positive powers of distinct dummies
    can be discarded only because their exponents are one here."""
    v = Counter()
    for a, coef in y.items():
        assert max(a[k-1:], default=0) <= 1
        h = sum(a)
        # A missing primary label would leave fewer than k active labels.
        def inner(i, t, weight, cs):
            if i == k-1:
                if t >= 2:
                    v[cs+(t,)] += (-1)**t*coef*weight
                return
            if a[i] < 2:
                return
            for j in range(2, min(t-2, a[i])+1):
                inner(i+1, t-j, weight*comb(a[i], j), cs+(j,))
        inner(0, h, 1, ())
    return v


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


@cache
def negative(w):
    """Nonnegative coefficients on binomial squares modulo invisible powers."""
    terms = Counter()
    support = [i for i, x in enumerate(w) if x]
    if len(support) <= 1:
        return terms
    a, b = support[:2]
    j, s = w[a], w[a]+w[b]

    def term(i):
        x = list(w)
        x[a], x[b] = i, s-i
        return tuple(x)

    for i in range(1, s):
        terms[term(i+1), term(i-1), -1] += Q(min(i, j)*(s-max(i, j)), s)
    for i, multiple in [(0, s-j), (s, j)]:
        for pair, amount in negative(term(i)).items():
            terms[pair] += Q(multiple, s)*amount
    return terms


def mixture(y, sign):
    """Return nonnegative weights on f=M_a+t M_b."""
    mix = Counter()
    for exp, coeff in y.items():
        d = sum(exp)//2
        a = []
        for x in exp:
            a.append(min(d, x))
            d -= a[-1]
        a = tuple(a)
        b = tuple(x-i for x, i in zip(exp, a))
        t = sign*(1 if coeff > 0 else -1)
        if a != b or t == 1:
            mix[a, b, t] += abs(coeff)/2
        for part in [a, b]:
            for pair, amount in negative(part).items():
                mix[pair] += amount*abs(coeff)/2
    return mix


def verify(y, mix, sign, d):
    residual = Counter()
    for (a, b, t), weight in mix.items():
        assert weight > 0 and abs(t) == 1 and sum(a) == d and sum(b) == d
        residual[add(a, a)] += weight
        residual[add(b, b)] += weight
        residual[add(a, b)] += 2*t*weight
    for mon, weight in y.items():
        residual[mon] -= sign*weight
    for mon, weight in residual.items():
        if weight:
            assert mon.count(2*d) == 1 and sum(mon) == 2*d
    return sum(mix.values())


def masks(n):
    return [tuple(1 if i in S else -1 for i in range(n))
            for S in combinations(range(n), n//2)]


def check_finite(k, h, mix, T):
    """Check the strict extra square at rational values of exp(eps X_j).

    This is conditional on positions. We do not integrate the positions
    here. The leading physical coefficient has a separate path test.
    """
    n = h-k+(h-k) % 2
    d, delta = h//2, Q(1, 2**(h//2+1))
    rows = masks(n)
    shape = len(next(iter(mix))[0])
    cond = [Q(0)]*shape
    weights = [1+(i % 2) for i in range(n-1)]+[0]
    for i in range(shape):
        total = 0
        first = [Q(0)]*n
        for r in rows:
            assert sum(r) == 0
            v = Q(n-1, n)*(r[i]-r[-1])
            assert abs(v) < 2
            total += v
            for j in range(n):
                first[j] += r[j]*v
            z = Q(2)**(1+sum(x*y for x, y in zip(weights, r)))
            cond[i] += v*(z-1/z)/2
        assert total == 0
        assert [x/len(rows) for x in first] == [
            int(j == i)-int(j == n-1) for j in range(n)]
        cond[i] /= len(rows)
    assert delta*2**(d+1) == 1

    @cache
    def value(alpha):
        return prod(x**a for x, a in zip(cond, alpha))

    inc = sum(v*(value(a)+t*value(b))**2
              for (a, b, t), v in mix.items())*delta**2/T
    assert inc > 0 and 0 < sum(mix.values()) < T
    return inc


def check(m):
    k, h, d = m+1, 4*m+2, 2*m+1
    y = shifted(h, k)
    v = actual_moment(y, k)
    wanted = {a: factorial(h)//prod(map(factorial, a))
              for a in compositions(h, k) if min(a) >= 2}
    assert {a: b for a, b in v.items() if b} == wanted
    mixes = [mixture(y, sign) for sign in (1, -1)]
    T = 1+max(verify(y, mix, sign, d) for sign, mix in zip((1, -1), mixes))
    scale = Q(1, 4**(d+1))/T
    print("m", m, "coordinates", len(wanted), "squares", *map(len, mixes),
          "common factor", scale, flush=True)
    if m <= 4:
        for mix in mixes:
            check_finite(k, h, mix, T)
        print("balanced masks, row deletion, conditional increments positive")
    negative.cache_clear()


if __name__ == "__main__":
    for m in range(2, 6):
        check(m)
    print("PASS")
