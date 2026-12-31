"""Exact support and collision probability for the distribution at 41.

Frequencies are given in 160 equal units.  The atom is kept separate.
"""
from collections import Counter, defaultdict
from fractions import Fraction as R

from eigen import P, critical, segments


def chi(a):
    b = pow(a, (P-1)//2, P)
    return -1 if b == P-1 else b


def components(rows):
    count = Counter()
    out = defaultdict(list)
    for r, x, mu, omega, a, b, w, v, sign in rows:
        if sign != -1:
            continue
        for s in range(40):
            if (s+r) % 4 != 3 or (s+r) % 5 == 0:
                continue
            if not mu:
                count[0] += 1
                continue
            phase = pow(omega, s, P*P)
            count[phase*x % P] += 1
            if a:
                out[r, phase].append((s, phase*v % (P*P), chi(phase*a)))
            else:
                assert r == 26 and phase == 1 and x == 7
    return count, out


def main():
    p = P
    rows = segments()
    count, out = components(rows)
    assert sum(count.values()) == 160 and count[0] == 16
    print("counts mod 41 in order 0 to 40")
    print(*(count[j] for j in range(p)))
    print("omitted:", *(j for j in range(p) if count[j] == 0))
    print("r phase center_mod_1681 character multiplicity")
    C = []
    for (r, phase), val in sorted(out.items()):
        assert len({x[1:] for x in val}) == 1
        _, c, e = val[0]
        n = len(val)
        print(r, phase, c, e, n)
        C.append((r, c, e, n))
    assert len(C) == 82 and sum(n for _, _, _, n in C) == 136
    print("multiplicities:", sorted(Counter(t[3] for t in C).items()))
    coincidences = [(a, b) for i, a in enumerate(C) for b in C[:i] if a[1] == b[1]]
    assert len(coincidences) == 1
    (a, b), = coincidences
    assert a[0] == 27 and b[0] == 15 and a[1] == 914 and a[2]*b[2] == -1
    lift = critical(rows)
    assert lift == {15: 2595, 27: 39577}
    print("one coincident pair:", a, b, lift)
    # First and second digits. A regular hit fills a child completely.
    # Each singular hit contributes a translated copy of p^3 times
    # the squares unless hidden by a regular hit.
    hits = Counter({7+p*t: 8 for t in range(p)})
    branches = Counter()
    for r, c, e, n in C:
        branches[c] += n
        for j in range(1, p):
            if chi(j) == e:
                hits[(c+p*j) % (p*p)] += 2*n
    assert sum(hits.values())+sum(branches.values()) == (160-16)*p
    pure = [c for _, c, _, _ in C if not hits[c]]
    print("full cylinders at level 2:", len(hits))
    print("visible singular copies:", len(pure), "in", len(set(pure)), "cylinders")
    sqvol = R(p, 2*(p+1))
    volume = R(len(hits), p*p)+R(len(pure), p**3)*sqvol
    print("Haar measure of support:", volume)
    # Collisions. For each k>=3 set d=k-1. Probability =
    # 1/100 + (A+B*d)/(160^2*p^d).
    slope0 = sum(n*n for _, _, _, n in C)
    uniform = 8*(2*count[7]-8)
    other = [0, 0]
    for _, c, e, n in C:
        for _, v, h, m in C:
            if c % p == v % p and c != v:
                other[int(h == e)] += n*m
    A = slope0+uniform+other[0]*R(p+1, p)+other[1]*R(p-1, p)
    B = R(slope0*(p-1), p)
    print("diagonal / uniform / opposite / same:", slope0, uniform, *other)
    print("A B:", A, B)
    # Direct enumeration from the disjoint source branches. Each phased
    # square is determined modulo p^k by its center and unit character.
    # At k=3 the center of an isolated branch can be given any next digit.
    nonsquare = next(x for x in range(2, p) if chi(x) < 0)
    for k in (1, 2, 3):
        q = p**(k-1)
        F = Counter({0: 16*q})
        for j in range(q):
            F[(7+p*j) % (p*q)] += 8
        for r, c, e, n in C:
            unit = 1 if e == 1 else nonsquare
            start = lift[r] if c == 914 else c
            for j in range(q):
                F[(start+p*unit*j*j) % (p*q)] += n
        assert sum(F.values()) == 160*q
        energy = R(sum(t*t for t in F.values()), (160*q)**2)
        print("level, support, collision:", k, len(F), energy)
        if k == 1:
            assert F == count
        if k == 2:
            assert len(F) == 1+len(hits)+len(set(pure))
        if k == 3:
            assert len(F) == 1+p*len(hits)+len(pure)
            assert energy == R(1, 100)+(A+2*B)/(160**2*q)


if __name__ == "__main__":
    main()
