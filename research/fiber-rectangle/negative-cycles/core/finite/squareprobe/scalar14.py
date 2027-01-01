"""Two single-pair measure increments without inputting either Lie value.

The moments have an external factor (X_+ - X_-)^2. A surviving monomial
uses exactly one of these two labels, with exponent two. Fourteen rows
leave degree twelve for the mask column differences. Standard library.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb, factorial as fac, prod
from cone_check import add, mixture, verify
from design14 import COLS, EQ, H, N, append, reduce
from label_rank import parts

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


constraints = {}
for i, row in enumerate(EQ):
    append(constraints, i, row)


@cache
def readout(a):
    """Lambda U^2 Y^a in per-monomial coordinates of Lambda(c.X)^14."""
    r = Counter()
    assert sum(a) == H-2
    for b in product(*(range(x+1) for x in a)):
        c = tuple(sorted((y for y in b+(H-2-sum(b), 2) if y), reverse=True))
        if c in COLS:
            r[c] += 2*(-1)**(H-2-sum(b))*prod(comb(x, y) for x, y in zip(a, b))
    v = [Q(r[c]*prod(map(fac, c)), fac(H)) for c in COLS]
    return reduce(v, constraints)[0]


# The depth-three test has only three labels here instead of four.
# At depth two this is the zero at (1,-1,0) in pairs.md.
append(constraints, len(EQ), readout((H-2,)+(0,)*(N-2)))
readout.cache_clear()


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
    for ell in sorted(parts(H-2, H, 1), key=lambda a: (len(a), a)):
        if len(ell) <= n-1:
            a = ell+(0,)*(N-1-len(ell))
            append(m, a, readout(a))
    return m


def main():
    ranks = [len(rows(n)) for n in range(3, N+1)]
    print("formal columns", len(COLS), "constraint rank", len(constraints),
          "rational ranks at 3..6 masks", *ranks)
    assert ranks == [2, 6, 8, 8] and len(COLS)-len(constraints) == 8
    # Equal weights on BOTH k=3 and k=4. Neither value enters.
    y = [fac(len(a))//prod(fac(j) for j in Counter(a).values()) for a in COLS]
    goal = reduce(y, constraints)[0]
    base = rows(5)
    assert len(base) == 8
    z, pol = reduce(goal, base)
    assert not any(z)
    pol = {a: c for a, c in pol.items() if c}
    sets = []
    for sign in (1, -1):
        mix = mixture(pol, sign)
        verify(pol, mix, sign, (H-2)//2)
        law = compress(mix)
        assert 1 <= len(law) <= 8
        assert all(sum(w*sq(k)[i] for k, w in law.items()) == sign*t
                   for i, t in enumerate(goal))
        print("sign", sign, "squares before and after", len(mix), len(law))
        for (a, b, t), w in law.items():
            assert min(*a, *b) >= 0 and sum(a) == sum(b) == (H-2)//2
            print(w, "|", *a, "|", t, "|", *b)
        sets.append(law)
    T = 1+max(sum(m.values()) for m in sets)
    print("T", T, "b", Q(1, (H-1)*4**(H//2))/T)
    assert all(sum(m.values()) < T for m in sets)
    print("PASS")


if __name__ == "__main__":
    main()
