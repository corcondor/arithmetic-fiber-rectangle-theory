"""Independent checks of two fixed cycle lengths and equal class counts."""
from collections import Counter
from itertools import combinations, product
from math import comb, prod
from random import Random
from dimension_two import Graph

if not __debug__:
    raise RuntimeError("Keep assertions enabled")


def graph(arms):
    g = Graph(2)
    for arm in arms:
        assert len(arm) <= 3
        x = 0
        for p in arm:
            u, v = g.vertex(), g.vertex()
            g.path(x, u, 1)
            for _ in range(p):
                g.path(u, v, 2)
            x = v
        g.path(x, 1, 10-3*len(arm))
    return g


def pair_sum(x):
    return sum(a*b for a,b in combinations(x, 2))


def formulas(arms):
    N = sum(comb(p, 2) for arm in arms for p in arm), pair_sum(list(map(prod, arms)))
    h = Counter()
    widths = sum(arms, ())
    for row in product(*(range(1, p+1, 2) for p in widths)):
        first = sum((p*p-z*z)//4 for p, z in zip(widths, row))
        t = []
        j = 0
        for arm in arms:
            t.append(prod(row[j:j+len(arm)]))
            j += len(arm)
        for signs in product((-1, 1), repeat=len(arms)-1):
            vals = [x*y for x, y in zip(t, signs+(1,))]
            h[first, (N[1]-pair_sum(vals))//2] += 1
    return N, h


def direct(arms):
    g = graph(arms)
    n, e = len(g.adj), len(g.edges)
    r = e-n+1
    degrees = sorted(Counter(map(len, g.adj)).items())
    lengths, counts, hist = g.direct()
    assert lengths == [4, 20]
    assert (counts, hist) == formulas(arms)
    a = sum(hist.values())
    assert a == 2**(len(arms)-1) * prod((x+1)//2 for x in sum(arms, ()))
    h = Counter(hist.values())
    print('arms', arms)
    print('vertices edges rank degree_counts', n, e, r, degrees)
    print('lengths totals', lengths, counts)
    print('normalized signings I V single M', 2**r, a, len(hist), h[1], max(h))
    print('hist', sorted(h.items()))
    return (n, e, r, degrees, counts, a), len(hist)


def small():
    a = direct(((3, 3), (9, 3), ()))
    b = direct(((9,), (3, 3, 3), ()))
    assert a[0] == b[0] and (a[1], b[1]) == (83, 65)


def gate_graph(prefix, switches=0, special=1):
    """prefix lists (P,Q,E,S,is_split); split assigns R to E.
    Each arm starts at 0 and ends at 1. The first prefix has length 4
    or 2. The last bundle always has length 2. Pad the middle.
    """
    lengths = list(range(3, 3+switches))
    D = 7+sum(d+1 for d in lengths)
    g = Graph(2)
    def bundle(u, w, width, d=2):
        for _ in range(width):
            g.path(u, w, d)

    u = g.vertex()
    bundle(0, u, special)
    for d in lengths:
        z, y = g.vertex(), g.vertex()
        g.path(u, z, 1)
        bundle(z, y, 3, d)
        u = y
    g.path(u, 1, 5)
    arms = []
    for p, q, e, s, split in prefix:
        assert p % 2 == q % 2 == s % 2 == 1 and e % 2 == 0
        for a, terminal in enumerate((e, s)):
            row = (p*q,) if a != split else (p, q)
            last = 0
            for w in row:
                u = g.vertex()
                bundle(last, u, w)
                last = u
            v = g.vertex()
            g.path(last, v, D-2*len(row)-2)
            bundle(v, 1, terminal)
            arms.append(row+(terminal,))
    return g, tuple(arms), D


def armstates(row):
    for x in product(*(range(p % 2, p+1, 2) for p in row)):
        u = sum((q*q-v*v)//4 for q, v in zip(row, x))
        y = prod(x)
        yield u, y
        if y:
            yield u, -y


def gate_formula(arms, switches=0, special=1):
    h = Counter()
    counts = [sum(comb(q, 2) for row in arms for q in row)+comb(special, 2)]
    counts += [3]*switches
    counts += [pair_sum([special*3**switches]+list(map(prod, arms)))]
    for row in product(*(armstates(arm) for arm in arms)):
        b, y = zip(*row)
        for z in range(1, special+1, 2):
            for mu in product((1, 3), repeat=switches):
                first = sum(b)+(special*special-z*z)//4
                mid = tuple((9-x*x)//4 for x in mu)
                last = (counts[-1]-pair_sum([z*prod(mu)]+list(y)))//2
                h[(first,)+mid+(last,)] += 1
    return tuple(counts), h


def gate_small(switches=0, special=1):
    results = []
    for split in (False, True):
        g, a, D = gate_graph([(3, 3, 2, 1, split)], switches, special)
        v, e = len(g.adj), len(g.edges)
        r = e-v+1
        deg = sorted(Counter(map(len, g.adj)).items())
        lengths, cnt, hist = g.direct(2+switches)
        assert lengths == [4]+list(range(6, 6+2*switches, 2))+[2*D]
        assert gate_formula(a, switches, special) == (cnt, hist)
        t = Counter(hist.values())
        I = sum(hist.values())
        assert I == 120*(2**switches)*((special+1)//2)
        print('two-arm group', a, 'extra', switches, 'special', special)
        print('vertices edges rank degree_counts', v, e, r, deg)
        print('lengths totals', lengths, cnt)
        print('normalized signings I V single M', 2**r, I, len(hist), t[1], max(t))
        print('hist', sorted(t.items()))
        results.append(((v, e, r, deg, lengths, cnt, I), len(hist)))
    assert results[0][0] == results[1][0] and results[0][1] != results[1][1]


def joint_checks():
    # A small consistency check independent of the graph traversal.
    from fractions import Fraction as F
    from pathlib import Path
    logs = Path(__file__).resolve().parent.parent/"results"
    old = (logs/"matched_two.txt").read_text(encoding="utf-8").splitlines()
    gates = (logs/"joint_gate.txt").read_text(encoding="utf-8").splitlines()
    def verify(lines, n, e, r, lengths, counts, hist):
        I = sum(hist.values())
        h = Counter(hist.values())
        assert lines[1].startswith(f"vertices edges rank degree_counts {n} {e} {r} ")
        assert lines[2] == f"lengths totals {lengths} {counts}"
        assert lines[3] == f"normalized signings I V single M {2**r} {I} {len(hist)} {h[1]} {max(h)}"
        assert lines[4] == "hist "+str(sorted(h.items()))
        assert max(0, 2*len(hist)-I) <= h[1] <= len(hist)
    assert (len(old), len(gates)) == (10, 20)
    for i, a in enumerate((((3,3),(9,3),()), ((9,),(3,3,3),()))):
        verify(old[5*i:], 43, 58, 16, [4, 20], *formulas(a))
    for t in (0,1):
        for b in (False, True):
            g, a, d = gate_graph([(3, 3, 2, 1, b)], t)
            v = len(g.adj)
            e = len(g.edges)
            verify(gates[5*(2*t+b):], v, e, e-v+1,
                   [4]+[6]*t+[2*d], *gate_formula(a, t))

    n = 0
    for i in range(101):
        for j in range(max(0, 2*i-100), i+1):
            alpha, beta = F(i,100), F(j,100)
            w = 2*alpha-beta
            rho = 2*(alpha-beta)/w if w else F(0)
            assert 0 <= rho <= 1 and 0 <= w <= 1
            assert (w*(1-rho/2), w*(1-rho)) == (alpha, beta)
            n += 1
    print("All six examples and", n, "feasible points on the 1% grid checked.")
    rng = Random(271828)
    trials = 0
    for g in (3,4,5,19,34):
        h, D = int(g**0.5), (2*g+1)**6
        for j in range(g+1):
            # Compare both placements, including the even terminal's
            # single state of zero signed sum.
            X = 2*rng.randrange(10**8, 10**9)+1
            P = (2*j-1)*X if j else X
            Q, S, E = P*D, ((2*g-1)*X if j else 1), 2*(g**3 if j else h)
            sig = []
            for a, b in [((P, Q, E), (P*Q, S)), ((P*Q, E), (P, Q, S))]:
                ways = 1
                for arm in [a,b]:
                    all_z = prod(p//2+1 for p in arm)
                    nonzero = prod((p+1)//2 for p in arm)
                    ways *= all_z+nonzero
                sig.append((sorted(a+b), prod(a), prod(b), ways))
            assert sig[0] == sig[1]
            assert sig[0][-1] == 2*(E+1)*prod((p+1)//2 for p in (P,Q,P*Q,S))
            trials += 1
    print("Presence and absence of a zero signed sum checked in", trials, "blocks.")


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="use the saved orbit counts")
    ap.add_argument("--groups", action="store_true", help="only run the two-arm groups")
    ap.add_argument("--arms", action="store_true", help="only run the two length-20 examples")
    opt = ap.parse_args()
    if not (opt.quick or opt.groups):
        small()
    if not (opt.quick or opt.arms):
        gate_small()
        gate_small(1)
    if not (opt.groups or opt.arms):
        joint_checks()
        print("PASS")
