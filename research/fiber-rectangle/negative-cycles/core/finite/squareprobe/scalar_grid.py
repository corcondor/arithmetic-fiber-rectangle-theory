"""Recover the scalar one-pair measurements by ordered grids.

Every input to grid has unequal nonzero marks and nonzero total.
The large external mark is differenced twice and each difference
monomial has total degree twelve. No design code is imported.
"""
from fractions import Fraction as Q
from functools import cache
from itertools import product, combinations
from math import comb, factorial as fac, prod
from pathlib import Path
from recover14 import grid

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


@cache
def at(m, y, x):
    # The probe label is included. Its large positive mark ensures
    # every active subset has nonzero sum, even with the negative mark.
    if len(y) < m-1:
        return 0
    c = tuple(sorted(y+(-sum(y),x,)))
    return sum(grid(m, t) for t in combinations(c, m+1) if x in t)


@cache
def moment(m, mon):
    # Mixed difference of total order h=14. Starting points are
    # spaced by sixteen so even intermediate nodes have distinct marks.
    assert sum(mon) == 12 and max(mon) <= 12
    result = Q(0)
    for b in product(*(range(j+1) for j in mon)):
        y = tuple(1+16*i+x for i, x in enumerate(b))
        u = at(m, y, 201)-2*at(m, y, 202)+at(m, y, 203)
        result += 2*(-1)**sum(b)*prod(comb(i, j) for i, j in zip(mon, b))*u
    # Two possible single labels of power two on the external pair.
    return result


def outcome(m, law):
    v = Q(0)
    for w, a, t, b in law:
        for c, d, mult in ((a, a, 1), (a, b, 2*t), (b, b, 1)):
            z = tuple(sorted((i+j for i, j in zip(c, d) if i+j), reverse=True))
            v += w*mult*moment(m, z)
    return v


def certificate():
    laws = {}
    for row in Path(__file__).with_name("scalar14.txt").read_text(
            encoding="utf8").splitlines():
        if row.startswith("sign "):
            sign = int(row.split()[1])
            assert sign in (1, -1) and sign not in laws
            laws[sign] = []
        if "|" in row:
            w, a, t, b = row.split("|")
            a, b = [tuple(map(int, x.split())) for x in (a, b)]
            assert Q(w) > 0 and abs(int(t)) == 1
            assert len(a) == len(b) == 5 and sum(a) == sum(b) == 6
            assert min(*a, *b) >= 0
            laws[sign].append((Q(w), a, int(t), b))
        if row.startswith("T "):
            _, T, _, scale = row.split()
    assert len(laws) == 2 and Q(scale)*Q(T) == Q(1, 13*4**7)
    for law in laws.values():
        assert len(law) == 8 and sum(row[0] for row in law) < Q(T)
    return laws, Q(scale)


if __name__ == "__main__":
    laws, b = certificate()
    v = {}
    for m in (2, 3):
        for s, law in laws.items():
            v[m, s] = b*outcome(m, law)
        assert v[m, 1] == -v[m, -1] > 0
        print("order", 14+m, "plus", v[m, 1], "minus", v[m, -1],
              "plus / (b*14!)", v[m, 1]/(b*fac(14)), flush=True)
    print("unequal grids", grid.cache_info().currsize)
    ratio = v[3, 1]/v[2, 1]
    L3 = ratio * Q(8*(4**4-18+5), fac(3))
    print("ratio", ratio, "recovered L3", L3)
    assert ratio == Q(16, 3) and L3 == 1728
    print("PASS")
