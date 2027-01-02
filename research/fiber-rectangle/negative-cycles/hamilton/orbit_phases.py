"""Check fixed-point counts for finite abelian edge labels, including
quotients by adding the two endpoint potentials. Python standard library.
"""
from collections import Counter
from itertools import product
from math import gcd, lcm, prod
from orbit_tours import bits, edge, hosts, rank, tours


def all_labels(mod):
    return list(product(*map(range, mod)))


def test(n, E, H, group, mod):
    # Work pointwise in a direct product of cyclic groups.
    m, h = len(E), len(H)
    A = all_labels(mod)
    Q = len(A)
    zero = (0,) * len(mod)
    exponent = lcm(*mod)
    plus = {(x, y): tuple((a+b) % q for a, b, q in zip(x, y, mod))
            for x in A for y in A}
    neg = {x: tuple(-a % q for a, q in zip(x, mod)) for x in A}
    order = {x: lcm(*(q//gcd(q, a) for a, q in zip(x, mod))) for x in A}

    def sub(x, y):
        return tuple(plus[a, neg[b]] for a, b in zip(x, y))

    def add(values):
        s = zero
        for x in values:
            s = plus[s, x]
        return s

    def dot(x, y):
        return sum(a*b*(exponent//q) for a, b, q in zip(x, y, mod)) % exponent

    # This dual group consists of the characters trivial on all changes
    # by the SUM of the endpoint potentials. Its size must equal |X|.
    K = {x for x in product(A, repeat=m)
         if all(add(x[i] for i, e in enumerate(E) if u in e) == zero
                for u in range(n))}
    perms = [tuple(t.bit_length()-1 for t in table) for _, table in group]
    potentials = {tuple(plus[x[u], x[v]] for u, v in E)
                  for x in product(A, repeat=n)}
    assert len(K)*len(potentials) == Q**m
    rep = {}
    labels = []
    for z in product(A, repeat=m):
        if z in rep:
            continue
        labels.append(z)
        for p in potentials:
            rep[sub(z, p)] = z
    assert len(labels) == len(K)
    # Check the common-label event and all character means via the
    # exact distribution of the evaluation of a random tour difference.
    H = [tuple(bits(t)) for t in H]
    dual = {a: [tuple(a if e in t else zero for e in range(m)) for t in H]
            for a in A}
    differences = {a: [sub(t, v) for t in dual[a] for v in dual[a]] for a in A}
    assert all(d in K for a in A for d in differences[a])
    orbits = set()
    orbit_pairs = {a: Counter() for a in A}
    common = 0
    for z in labels:
        orbit = min(rep[tuple(z[j] for j in perm)] for perm in perms)
        if orbit in orbits:
            continue
        orbits.add(orbit)
        vals = [add(z[j] for j in t) for t in H]
        common += len(set(vals)) == 1
        for a in A:
            zeta = [dot(a, v) for v in vals]
            orbit_pairs[a].update((x-y) % exponent for x in zeta for y in zeta)
    burnside = fixed_mono = 0
    expected = {a: Counter() for a in A}
    for perm in perms:
        U = {sub(tuple(u[j] for j in perm), u) for u in K}
        Xfix = [z for z in labels if z == rep[tuple(z[j] for j in perm)]]
        assert len(U)*len(Xfix) == len(K)
        burnside += len(Xfix)
        fixed_mono += sum(len({add(z[j] for j in t) for t in H}) == 1 for z in Xfix)
        for a in A:
            # The order of d modulo U is the number of equally likely
            # evaluation outcomes over the fixed configurations.
            num = 0
            for d in differences[a]:
                x = d
                j = 1
                while x not in U:
                    x = tuple(plus[b, c] for b, c in zip(x, d))
                    j += 1
                    assert j <= exponent
                assert len(Xfix) % j == 0 and exponent % j == 0
                for v in range(0, exponent, exponent//j):
                    expected[a][v] += len(Xfix)//j
                num += j == 1
            if a != zero:
                assert num >= h
                # Prove the power bound without any rounded logarithms.
                level = 0
                while order[a]**(level+1) <= len(U):
                    level += 1
                assert num <= h*(1 << level)
    assert (burnside, fixed_mono) == (len(orbits)*len(group), common*len(group))
    for a in A:
        assert expected[a] == Counter({v: w*len(group) for v, w in orbit_pairs[a].items()})
    assert common*Q**(h-1) >= len(orbits)
    return len(orbits), common


def conditional():
    for s in range(1, 9):
        # Delete (0, 3) in K33 and insert a path of length 2s.
        n = 5+2*s
        P = [0]+list(range(6, n))+[3]
        E = [(a, b) for a in range(3) for b in range(3, 6) if (a, b) != (0, 3)]
        E += [edge(u, v) for u, v in zip(P, P[1:])]
        H = [x for _, x in tours(n, E)]
        assert len(H) == 4 and len(E)-n+1 == 4
        assert rank(t ^ H[0] for t in H) == 3
        assert all(t.bit_count() % 2 for t in H)
    print("Even replacement paths of lengths 2 to 16 in K33: 4 tours, affine rank 3, cycle rank 4.")


def run():
    conditional()
    for mod in [(2,), (3,), (4,), (2, 2), (5,), (6,)]:
        groups = families = 0
        for n in (3, 4):
            for E, T, aut in hosts(n):
                # Avoid recomputing duplicate subgroups. H is all tours
                # or one orbit of tours under that subgroup.
                masks = [x for _, x in T]
                subgroups = {tuple(aut), tuple(g for g in aut if g[0][0] == 0),
                             tuple(g for g in aut if g[0] == tuple(range(n)))}
                for group in sorted(subgroups):
                    groups += 1
                    family_set = {tuple(sorted(masks))}
                    for t in masks:
                        family_set.add(tuple(sorted({sum(table[i] for i in bits(t))
                                                     for _, table in group})))
                    for H in sorted(family_set):
                        families += 1
                        if n == 4 and len(E) == 6 and len(H) == 3 and len(group) == 24:
                            ex = test(n, E, H, group, mod)
                        else:
                            test(n, E, H, group, mod)
        print("mod", mod, "groups", groups, "families", families,
              "K4 (orbits, common)", ex)
    print("Character distributions, potential quotients and orbit counts agree.")


if __name__ == "__main__":
    run()
