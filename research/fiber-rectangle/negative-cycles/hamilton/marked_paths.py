"""All eleven-vertex rooted graphs for which a forced path can
change the binary rank beyond the characteristic-zero increment.
The input is the list of deleted graphs from paths_by_pairs.cpp.
"""
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

from path_lifts import affine, comp, example, turns, inspect, nonunit, bvector
from tour_groups import adjacent, differences, smith, three, tours


# With the root distinguished the initial one-element root cell is last.
# The result is a complete adjacency bit mask, so equality is witnessed
# by an actual graph isomorphism carrying the marked vertex to the mark.
def canonical(E, root=None):
    # Ordered, equitable refinement, followed by all choices of an
    # individual vertex in the first smallest nonsingleton cell.
    N = adjacent(E)
    V = set(range(len(N)))

    def rec(part):
        while True:
            updated = []
            for cell in part:
                sub = defaultdict(set)
                for v in cell:
                    sub[tuple(len(t & N[v]) for t in part)].add(v)
                updated.extend(sub[k] for k in sorted(sub))
            if updated == part:
                break
            part = updated
        if len(part) == len(N):
            s = [min(t) for t in part]
            return sum(1 << (b*(b-1)//2+a) for b in range(len(s)) for a in range(b)
                       if s[a] in N[s[b]])
        _, j = min((len(t), i) for i, t in enumerate(part) if len(t) > 1)
        cell = part[j]
        return min(rec(part[:j]+[{a}, cell-{a}]+part[j+1:]) for a in cell)
    return rec([V] if root is None else [V-{root}, {root}])


def candidate_masks(ident):
    # In this independent calculation, DFS the Hamilton paths by
    # inserting a temporary universal vertex, then forgetting it.
    E = example(ident, 1023)
    H = tours(E)
    P = sorted(set(turns(E, H, 10)[0]))
    for r in range(6, 11):
        for subset in combinations(range(10), r):
            N = {u: set() for u in subset}
            for a, b in P:
                if a in N and b in N:
                    N[a].add(b)
                    N[b].add(a)
            if sum(odd for _, odd in comp(N)) >= 2:
                yield sum(1 << u for u in subset)


def six_certificate(H, cc):
    # Is there a six-element relation seen by a component indicator?
    words = [bvector(row) for row in H]
    labels = [bvector(z) for z in zip(*cc)]
    for idx in combinations(range(len(H)), 6):
        w = z = 0
        for j in idx:
            w ^= words[j]
            z ^= labels[j]
        if not w and z:
            return idx
    return ()


def run():
    lines = Path(__file__).with_name("paths_by_pairs.txt").read_text(encoding="utf-8").splitlines()
    assert lines[:2] == ["bases 274668", "candidates 63"]
    ids = list(map(int, lines[2:]))
    assert len(ids) == len(set(ids)) == 63
    keys = set()
    roots = {}
    hist = Counter()
    cores = defaultdict(list)
    scanned = 0
    marked_counts = Counter()
    for ident in ids:
        J = example(ident, 0)
        cj = canonical(J)
        assert cj not in keys
        keys.add(cj)
        masks = list(candidate_masks(ident))
        assert masks
        hist[len(masks)] += 1
        for m in masks:
            E = example(ident, m)
            ident2 = canonical(E, 10)
            if ident2 in roots:
                assert roots[ident2][0] == ident
                continue
            H = tours(E)
            p, gain, odd, cc = turns(E, H, 10)
            assert odd >= 2
            marks = [v for v in range(11) if turns(E, H, v)[2] >= 2]
            marked_counts[len(marks)] += 1
            aug = [row+tuple(b[i] for b in cc) for i, row in enumerate(H)]
            rho = affine(aug)-affine(H)
            assert 0 <= rho <= odd-1
            extra = canonical(E)
            flags = (three(E), all(0 < sum(x) < len(H) for x in zip(*H)))
            # Directly enumerate the lifted graph and check the increment.
            h2, r2, a2, add, torsion = inspect(E, H, (10,), True, True)
            assert add == gain and a2-affine(H)-gain == rho and h2 == 2*len(H)
            scanned += len(H)
            root_data = (ident, m, rho, len(E), len(H), affine(H), odd, gain,
                         *map(int, flags), extra)
            roots[ident2] = root_data
            if not rho:
                continue
            # Every retained graph has a one-dimensional relation space,
            # and the rank correction is detected by one relation of size 6.
            assert rho == 1 and odd == 2 and gain == 4 and len(H) in (6, 8)
            assert affine(H)+2 == len(H)
            assert r2 == a2 == len(H)+3 and not torsion
            assert nonunit(smith(differences(H))) == [2]
            idx = six_certificate(H, cc)
            assert len(idx) == 6 and len(set(p[i] for i in idx)) == 6
            Z = [e for e, col in zip(E, zip(*H)) if any(col)]
            cores[canonical(Z, 10)].append((ident2, Z, idx))
    names = {27568128739602432: "A", 29154944762250380: "B", 2221377184597152: "C"}
    assert set(cores) == set(names)
    assert len(roots) == len({t[-1] for t in roots.values()}) == 251
    positive = [t for t in roots.values() if t[2]]
    assert len(positive) == 27 and sum(t[8] for t in positive) == 21
    assert sum(t[9] for t in positive) == 1 and len({t[0] for t in positive}) == 11
    print("J", len(keys), "neighbor choices", sum(k*v for k, v in hist.items()),
          "histogram", sorted(hist.items()))
    print("rooted", len(roots), "unrooted", len({t[-1] for t in roots.values()}),
          "direct tours before and after", scanned, 2*scanned)
    print("number of qualifying marks", sorted(marked_counts.items()))
    print("rho counts", sorted(Counter(t[2] for t in roots.values()).items()))
    print("rho positive: J", len({t[0] for t in positive}), "3-connected", sum(t[8] for t in positive),
          "all edges variable", sum(t[9] for t in positive))
    print("number of edges, tours for positive", sorted(Counter(t[3:5] for t in positive).items()))
    byname = {}
    for key, name in names.items():
        cases = cores[key]
        assert len(cases) == dict(A=1, B=6, C=20)[name]
        # Generate the positive family independently by adding all subsets
        # of missing edges which individually add no Hamilton cycle.
        basekey, Z, idx = cases[0]
        H = tours(Z)
        extras = [e for e in combinations(range(11), 2) if e not in Z
                  and len(tours(Z+[e])) == len(H)]
        seen = set()
        for b in range(len(extras)+1):
            for U in combinations(extras, b):
                E = Z+list(U)
                assert len(tours(E)) == len(H)
                seen.add(canonical(E, 10))
        assert seen == {k for k, _, _ in cases}
        print("core", name, "id", key, "edges", Z, "extras", extras)
        print("representative", *roots[basekey][:2], "six relation in lex order", idx)
        print("extensions", len(seen), "by edge count",
              sorted(Counter(roots[k][3] for k in seen).items()))
        for k, _, relation in cases:
            byname[k] = name, ",".join(map(str, relation))
    print("root_key J neighbors rho edges tours binary odd gain three all_variable unrooted_key core relation")
    for key, t in sorted(roots.items()):
        print(key, *t, *byname.get(key, ("-", "-")))
    print("Deleted graph candidates, rooted isomorphisms, ranks, lifted tours and cores agree.")


if __name__ == "__main__":
    run()
