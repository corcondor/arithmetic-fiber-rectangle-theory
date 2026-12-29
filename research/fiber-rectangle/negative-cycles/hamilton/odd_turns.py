"""Three-connected graphs with r disjoint odd cycles in the turn graph
and exactly r*g tours. Run with Python 3.10+ and the standard library.
"""
from itertools import combinations
from path_lifts import affine, comp, nonunit, turns
from tour_groups import adjacent, differences, pair, smith, three, tours


def wheel(g):
    E = [pair(i, (i+1) % g) for i in range(g)]+[(i, g) for i in range(g)]
    return E, g, tours(E)


def as_sets(E, H):
    return [frozenset(e for e, x in zip(E, v) if x) for v in H]


def as_rows(E, T):
    return sorted(tuple(int(e in f) for e in E) for f in T)


def components(E, H, v):
    p = turns(E, H, v)[0]
    N = {u: set() for a in p for u in a}
    for a, b in p:
        N[a].add(b)
        N[b].add(a)
    assert set(map(len, N.values())) == {2} and len(set(p)) == len(p)
    cc = comp(N)
    assert all(odd for _, odd in cc)
    return sorted(tuple(sorted(D)) for D, _ in cc)


def double(E, v, H):
    # Attach an outer cycle in the order l_i,u_i,r_i,l_(i+1),...
    # z_i is a neighbor of the deleted v. All nondeleted names remain.
    assert v == len(adjacent(E))-1
    z = sorted(adjacent(E)[v])
    k = len(z)
    w = v+3*k
    u = {a: v+3*i+1 for i, a in enumerate(z)}
    outer = {pair(v+i, v+((i+1) % (3*k))) for i in range(3*k)}
    new = [e for e in E if v not in e]+sorted(outer)
    new += [(a, u[a]) for a in z]+[(u[a]+s, w) for a in z for s in (-1, 1)]
    results = []
    for T in as_sets(E, H):
        xy = [a for a in z if (a, v) in T]
        assert len(xy) == 2
        for s in (-1, 1):
            C = {e for e in T if v not in e} | outer
            for a in xy:
                C.remove(pair(u[a], u[a]+s))
                C.add((a, u[a]))
                C.add((u[a]+s, w))
            results.append(C)
    return new, w, as_rows(new, results)


def pole():
    # Royle's example. Two Petersen graphs minus a vertex, four links.
    V = list(combinations(range(5), 2))[1:]
    P = [(i, j) for i, j in combinations(range(9), 2) if set(V[i]).isdisjoint(V[j])]
    E = P+[(a+9, b+9) for a, b in P]+[(6, 17), (7, 9), (8, 16), (0, 15)]
    H = tours(E)
    assert three(E) and len(H) == 1 and adjacent(E)[1] == {3, 5, 7}
    C = as_sets(E, H)[0]
    assert (1, 3) in C and (1, 5) in C and (1, 7) not in C
    # Independent traversal from each pair of ports after deleting 1.
    N = adjacent(E)
    def walk(a, end, rest):
        if a == end:
            return int(not rest)
        return sum(walk(b, end, rest-{b}) for b in N[a] & rest)
    tests = [walk(a, b, set(range(18))-{1, a}) for a, b in combinations((3, 5, 7), 2)]
    assert tests == [1, 0, 0]
    return [e for e in E if 1 not in e], {e for e in C if 1 not in e}


def trim(E, v, H, r):
    # Replacing a vertex by a forced three-terminal piece keeps all
    # external links. Reroute the unused one to the inner vertex z_i.
    cc = components(E, H, v)
    if len(cc) == r:
        return E, v, H
    assert 0 < r < len(cc)
    inner, used = pole()
    # Keep every left component. Remove only complete right components.
    # In the last doubling the right neighbors are congruent to v+2 mod 3.
    right = [D for D in cc if all((x-v) % 3 == 2 for x in D)]
    assert len(cc) == 2*len(right) and r >= len(right)
    remove = {x for D in right[:len(cc)-r] for x in D}
    # Check the compressed graph separately after deleting disabled links.
    compact = [e for e in E if not (v in e and remove.intersection(e))]
    surviving = [C for C in as_sets(E, H) if {pair(x, v) for x in remove}.isdisjoint(C)]
    if len(adjacent(E)) <= 32:
        assert tours(compact) == as_rows(compact, surviving)
    T = surviving
    for x in sorted(remove):
        N = adjacent(E)
        a, b = sorted(N[x]-{v})
        assert N[x] == {a, b, v}
        target, = N[x-1]-{x-2, x}
        assert target not in (a, b, v)
        p = dict(zip([i for i in range(18) if i != 1], [x]+list(range(len(N), len(N)+16))))
        def expand(edges, signature):
            S = {e for e in edges if x not in e}
            S.update(pair(p[i], p[j]) for i, j in (used if signature else inner))
            S.update((pair(a, p[3]), pair(b, p[5])))
            if signature:
                assert pair(a, x) in edges and pair(b, x) in edges and pair(v, x) not in edges
            else:
                S.add(pair(target, p[7]))
            return S
        E = sorted(expand(E, False))
        T = [expand(C, True) for C in T]
    return E, v, as_rows(E, T)


def check(E, v, H, r, g, direct=False):
    n = len(adjacent(E))
    assert len(E) == len(set(E))
    assert len(H) == len(set(H)) == r*g
    assert three(E) and len(adjacent(E)[v]) == r*g
    if direct:
        assert H == tours(E)
    for T in as_sets(E, H):
        N = adjacent(T)
        assert len(N) == n and all(len(s) == 2 for s in N)
        seen = set()
        queue = [0]
        while queue:
            i = queue.pop()
            if i not in seen:
                seen.add(i)
                queue.extend(N[i])
        assert len(seen) == n
    assert list(map(len, components(E, H, v))) == [g]*r
    _, gain, odd, cc = turns(E, H, v)
    assert (gain, odd) == (r*(g-1), r)
    aug = [p+tuple(z[i] for z in cc) for i, p in enumerate(H)]
    assert affine(H) == r*(g-1) and affine(aug) == r*g-1
    sn = smith(differences(H))
    assert len(sn) == r*g-1 and nonunit(sn) == [2]*(r-1)
    assert set(smith(differences(aug))) == {1}
    assert len({tuple(sum(x) % 2 for x in zip(*(p for p, b in zip(H, C) if b)))
                for C in cc}) == 1
    print("g", g, "r", r, "vertices", n, "edges", len(E), "tours", len(H),
          "rho", r-1, "first", 2*g if r > 1 else "-", "direct", int(direct))


def make(g, r):
    E, v, H = wheel(g)
    count = 1
    while count < r:
        E, v, H = double(E, v, H)
        count *= 2
    return trim(E, v, H, r)


def run():
    pole()
    print("Royle graph: all 153 two-vertex deletions connected. Port counts 1 0 0.")
    for g, top in [(3, 4), (5, 2), (7, 2)]:
        b = 1
        t = wheel(g)
        while True:
            check(*t, b, g, True)
            if b == top:
                break
            t = double(*t)
            b *= 2
    for g, r in [(3, 3), (5, 3), (3, 7), (3, 8), (5, 4), (9, 2), (11, 2)]:
        check(*make(g, r), r, g)
    print("All constructed cycles, turn components, parity relations and integer ranks agree.")


if __name__ == "__main__":
    run()
