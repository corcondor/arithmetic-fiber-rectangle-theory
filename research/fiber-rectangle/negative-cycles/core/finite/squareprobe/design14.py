"""Two small rational laws on 14 rows. No bracket values in the construction.

Read a line w | a | t | b as w times (Y^a+t Y^b)^2, Y_i=X_i-X_6.
The two signs use a common T. The unspent mass is for the uniform masks.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb, factorial as fac, prod

from cone_check import add, mixture, verify
from label_rank import parts, mixed_rows

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

H, N = 14, 6
COLS = [a for a in parts(H, H) if len(a) in (3, 4)]
EQ = list(mixed_rows(H, COLS))


def reduce(v, base):
    """Reduce modulo existing rows and track their coefficients."""
    v = list(map(Q, v))
    rep = Counter()
    for i, (b, r) in base.items():
        a = v[i]
        if a:
            for j in range(len(v)):
                v[j] -= a*b[j]
            for key, x in r.items():
                rep[key] += a*x
    return tuple(v), rep


def append(base, key, v):
    # In insertion order, each new pivot row vanishes at all earlier pivots.
    z, relation = reduce(v, base)
    if not any(z):
        return relation
    j = next(i for i, c in enumerate(z) if c)
    coeff = {k: -x/z[j] for k, x in relation.items() if x}
    coeff[key] = 1/z[j]
    base[j] = tuple(x/z[j] for x in z), coeff


constraints = {}
for i, row in enumerate(EQ):
    append(constraints, i, row)


@cache
def readout(a):
    """Polynomial in differences as a row on the symmetric coefficients.
    COLS indexes coefficients in Lambda(sum_i c_i X_i)^14, per monomial.
    """
    r = Counter()
    for b in product(*(range(x+1) for x in a)):
        c = tuple(sorted((y for y in b+(H-sum(b),) if y), reverse=True))
        if c in COLS:
            r[c] += (-1)**(H-sum(b))*prod(comb(x, y) for x, y in zip(a, b))
    v = [Q(r[c]*prod(map(fac, c)), fac(H)) for c in COLS]
    return reduce(v, constraints)[0]


@cache
def sq(key):
    a, b, t = key
    return tuple(x+y+2*t*z for x, y, z in zip(
        readout(add(a, a)), readout(add(b, b)), readout(add(a, b))))


def compress(mix):
    """Eliminate positive dependencies using rational arithmetic."""
    kept = {}
    base = {}
    for key, w in mix.items():
        assert w > 0 and key not in kept
        rel = append(base, key, sq(key))
        kept[key] = w
        if rel is None:
            continue
        direction = {k: -c for k, c in rel.items() if c}
        direction[key] = Q(1)
        alpha = min(kept[k]/v for k, v in direction.items() if v > 0)
        for k, t in direction.items():
            kept[k] -= alpha*t
            assert kept[k] >= 0
            if not kept[k]:
                del kept[k]
        base = {}
        for k in kept:
            assert append(base, k, sq(k)) is None
    return kept


def rows(n):
    m = {}
    for ell in sorted(parts(H, H, 1), key=lambda a: (len(a), a)):
        if len(ell) <= n-1:
            a = ell+(0,)*(N-1-len(ell))
            append(m, a, readout(a))
    return m


def main():
    ranks = [len(rows(n)) for n in range(3, N+1)]
    print("formal columns", len(COLS), "constraint rank", len(constraints),
          "rational ranks at 3..6 masks", *ranks)
    assert ranks == [2, 6, 9, 9] and len(COLS)-len(constraints) == 9
    # Equal weights on BOTH k=3 and k=4. Neither value enters.
    y = [fac(len(a))//prod(fac(j) for j in Counter(a).values()) for a in COLS]
    goal = reduce(y, constraints)[0]
    base = rows(6)
    assert len(base) == 9
    z, pol = reduce(goal, base)
    assert not any(z)
    pol = {a: c for a, c in pol.items() if c}
    sets = []
    for sign in (1, -1):
        mix = mixture(pol, sign)
        verify(pol, mix, sign, H//2)
        law = compress(mix)
        assert 1 <= len(law) <= 9
        assert all(sum(w*sq(k)[i] for k, w in law.items()) == sign*t
                   for i, t in enumerate(goal))
        print("sign", sign, "squares before and after", len(mix), len(law))
        for (a, b, t), w in law.items():
            assert min(*a, *b) >= 0 and sum(a) == sum(b) == H//2
            print(w, "|", *a, "|", t, "|", *b)
        sets.append(law)
    T = 1+max(sum(m.values()) for m in sets)
    print("T", T, "b", Q(1, 4**(H//2+1))/T)
    assert all(sum(m.values()) < T for m in sets)
    print("PASS")


if __name__ == "__main__":
    main()
