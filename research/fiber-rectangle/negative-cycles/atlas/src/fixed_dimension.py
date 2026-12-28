"""Small-graph checks of the fixed-dimension argument. Python 3.10+, NetworkX.

Check the canonical two-terminal decomposition and expansion as sets of
edge monomials (hence for all signs simultaneously). Separately test the
weighted-cycle argument in every 3-connected graph of the atlas.
"""
from collections import Counter, defaultdict
from itertools import combinations, product
from functools import lru_cache
from math import comb
import networkx as nx

if not __debug__:
    raise RuntimeError("Keep assertions enabled.")
totals = Counter()


def edge(x, y):
    return (x, y) if x < y else (y, x)


def edges(g):
    return frozenset(edge(x, y) for x, y in g.edges())


def points(E):
    return {v for t in E for v in t}


def route(p):
    return frozenset(edge(x, y) for x, y in zip(p, p[1:]))


def closed(p):
    return route(p + p[:1])


def polygons(g):
    # Distinct starts and directions are suppressed here, not in the expansion.
    def visit(p):
        for y in g[p[-1]]:
            if y == p[0] and len(p) >= 3 and p[1] < p[-1]:
                yield p
            if y > p[0] and y not in p:
                yield from visit(p + [y])
    for x in sorted(g):
        yield from visit([x])


def components(g, x, y):
    # Split the edges at x,y, including an xy edge as its own piece.
    if g.has_edge(x, y):
        yield frozenset([edge(x, y)])
    for part in nx.connected_components(nx.subgraph_view(g, filter_node=lambda v: v not in (x, y))):
        yield frozenset(edge(u, v) for u in part for v in g[u])


def cores(g, E, s, t):
    root = edge(s, t)
    assert root not in E
    h = g.copy()
    h.add_edge(s, t)
    T = E | {root}
    possible = {frozenset([e]) for e in E}
    for a, b in combinations(sorted(h), 2):
        far = frozenset().union(*(f for f in components(h, a, b) if root not in f))
        if far and far < E:
            possible.add(far)
    take = [F for F in possible if not any(F < q for q in possible)]
    if len(E) <= 9:
        # Confirm the definition by scanning every nonempty proper subset.
        brute = []
        for r in range(1, len(E)):
            for S in combinations(sorted(E), r):
                F = frozenset(S)
                if len(points(F) & points(T-F)) == 2:
                    brute.append(F)
        assert set(take) == {q for q in brute if not any(q < u for u in brute)}
        totals["all_subsets"] += 1
    assert frozenset().union(*take) == E and sum(map(len, take)) == len(E)
    Q = {tuple(sorted(points(F) & points(T-F))): F for F in take}
    assert len(Q) == len(take) and root not in Q
    K = nx.Graph(list(Q) + [root])
    assert len(K) >= 4 and nx.node_connectivity(K) >= 3
    return Q


def expand(edgeset, data):
    for parts in product(*(data[e][0] for e in edgeset)):
        yield frozenset().union(*parts)


def expanded(g, s, t, data):
    paths, cycles = set(), set()
    for f in data.values():
        cycles.update(f[1])
    for p in nx.all_simple_paths(g, s, t):
        paths.update(expand(route(p), data))
    for p in polygons(g):
        cycles.update(expand(closed(p), data))
    return paths, cycles


def inspect(g, W):
    E = edges(g)
    lengths = lambda F: sum(W[e] for e in F)
    C = {closed(p) for p in polygons(g)}
    all_lengths = set(map(lengths, C))
    k = len(all_lengths)
    assert k >= 1

    @lru_cache(None)
    def network(F, s, t):
        assert s < t
        if len(F) == 1:
            assert F == {edge(s, t)}
            return {F}, set(), 0, "edge"
        G = nx.Graph(sorted(F))
        assert (s in G and t in G)
        cut = set(nx.articulation_points(G))
        par = list(components(G, s, t))
        if cut:
            kind = "S"
            parts = [frozenset(edge(*p) for p in row) for row in nx.biconnected_component_edges(G)]
            Q = {tuple(sorted(points(q) & (cut | {s, t}))): q for q in parts}
            assert len(Q) == len(parts)
        elif len(par) > 1:
            kind = "P"
        else:
            kind = "R"
            Q = cores(G, F, s, t)
        totals[kind] += 1
        if kind == "P":
            branches = [network(f, s, t) for f in par]
            assert all(v[3] != "P" for v in branches)
            paths = set().union(*(v[0] for v in branches))
            cycles = set().union(*(v[1] for v in branches))
            for a, b in combinations(branches, 2):
                cycles.update(x | y for x, y in product(a[0], b[0]))
            rho = len(branches)-1
        else:
            data = {e: network(f, *e) for e, f in Q.items()}
            skeleton = nx.Graph(list(Q))
            branches = list(data.values())
            if kind == "S":
                assert all(v[3] != "S" for v in branches)
                assert nx.is_tree(skeleton) and max(dict(skeleton.degree()).values()) <= 2
            paths, cycles = expanded(skeleton, s, t, data)
            rho = len(Q)-len(skeleton)+1
            if kind == "R":
                assert len(Q)+1 <= 3*rho
        rank = lambda U: len(U)-len(points(U))+1
        assert rank(F) == rho + sum(rank(f) for f in (par if kind == "P" else Q.values()))
        assert paths == {route(p) for p in nx.all_simple_paths(G, s, t)}
        assert cycles == {closed(p) for p in polygons(G)}
        assert set().union(*paths) == F
        P = set(map(lengths, paths))
        assert 1 <= len(P) <= k
        assert len(paths) <= 2**rank(F) and len(cycles) < 2**rank(F)
        if kind != "S":
            # Some two terminal paths form a cycle.
            assert any(all(z in points(c) for z in (s, t)) for c in cycles)
        for p, _, _, _ in branches:
            T = set(map(lengths, p))
            if kind == "P":
                assert T <= P
            else:
                assert any(v > min(T) and all(x-min(T)+v in P for x in T) for v in P)
        height = max(z[2] for z in branches)+1
        assert height <= 4*k*comb(k+2, 3)+1
        return paths, cycles, height, kind

    for e in sorted(E):
        p, c, height, kind = network(E-{e}, *e)
        assert {f | {e} for f in p} | c == C
        assert len(c) + len(p) == len(C)
        totals["roots"] += 1
        totals["maxdepth"] = max(totals["maxdepth"], height)
        totals["monomials"] += len(C)
    network.cache_clear()


def interval_test(g, C, W, lengths):
    # Geometric arcs are represented by the indices of their vertices, including ends.
    n = len(C)
    K = len(lengths)
    circle = closed(C)
    L = sum(W[e] for e in circle)
    pos = {v: i for i, v in enumerate(C)}
    def forward(i, j):
        return [(i + a) % n for a in range((j-i) % n + 1)]
    def arc(i, j):
        p = forward(i, j)
        return sum(W[edge(C[a], C[b])] for a, b in zip(p, p[1:]))
    def shorter(i, j):
        if 2*arc(i,j) > L:
            i,j = j,i
        return i, j
    def mixed(i, j, x, y):
        return len({i,j,x,y}) == 4 and (((x-i) % n < (j-i) % n) != ((y-i) % n < (j-i) % n))
    choices = defaultdict(list)
    chords = {edge(pos[a],pos[b]) for a,b in edges(g)-circle if a in pos and b in pos}
    for i,j in chords:
        choices[i,j].append((W[edge(C[i],C[j])], (i,j)))
    blocks = []
    for h in nx.connected_components(g.subgraph(set(g)-set(C))):
        ends = sorted({pos[v] for a in h for v in g[a] if v in pos})
        assert 3 <= len(ends) <= 1+2*K*K
        block_id = len(blocks)
        blocks.append(set(ends))
        for i,j in combinations(ends,2):
            a,b = C[i],C[j]
            for p in nx.all_simple_paths(g.subgraph(h | {a,b}),a,b):
                if len(p) > 2:
                    choices[i,j].append((sum(W[e] for e in route(p)), block_id))
    records = []
    for (a,b),items in sorted(choices.items()):
        i,j = shorter(a,b)
        s = arc(i,j)
        t,bridge = min(items, key=lambda x: x[0]==s)
        records.append((i,j,s,t,bridge))
        if (a,b) in chords and bridge != (a,b):
            records.append((i,j,s,W[edge(C[i],C[j])],(a,b)))
    H = 2*K*K*(2+K+K*K)
    for i in range(n):
        seen = [q for q in records if i in forward(*q[:2])]
        assert len(seen) <= H
    for i,j,s,t,b in records:
        assert s+t in lengths and L-s+t in lengths
        if isinstance(b,tuple):
            assert any(mixed(i,j,*z[:2]) and z[-1]!=b for z in records)
    marked = set()
    for i,j,s,t,b in records:
        if s!=t or 0 in forward(i,j):
            marked.update((i,j))
    assert all(B & marked for B in blocks)
    operations = []
    for i,j,s,t,b in records:
        if s != t:
            operations.append((set(forward(i,j)), {b}, t-s))
    for A,B in combinations(records,2):
        i,j,s,t,b = A
        x,y,v,w,c = B
        if s != t or v != w or b == c or not mixed(i,j,x,y):
            continue
        one,two = forward(i,j),forward(x,y)
        delta = 2 * sum(W[edge(C[a],C[d])] for a,d in zip(one,one[1:]) if a in two and d in two)
        assert delta > 0 and L+delta in lengths
        operations.append((set(one+two),{b,c},delta))
    possible, used, bridges = {L}, set(), set()
    for r,b,u in sorted(operations,key=lambda row: len(row[0])):
        if r & used or b & bridges:
            continue
        used.update(r)
        bridges.update(b)
        possible.update({v+u for v in possible})
        assert possible <= lengths
    totals["operations"] += len(operations)
    totals["weighted_cycles"] += 1


def main():
    print("NetworkX", nx.__version__, flush=True)
    for g in nx.graph_atlas_g():
        if len(g) < 3 or not nx.is_biconnected(g):
            continue
        totals["biconnected"] += 1
        solid = nx.node_connectivity(g)>=3
        if solid:
            totals["rigid_graphs"] += 1
        E = sorted(edges(g))
        for W in [dict.fromkeys(E, 1), {e:1+((i*17+e[0]*3+e[1])%5) for i,e in enumerate(E)}]:
            inspect(g,W)
            if solid:
                P = list(polygons(g))
                lengths = {sum(W[e] for e in closed(c)) for c in P}
                for c in P:
                    interval_test(g,c,W,lengths)
        if totals["biconnected"]%100==0:
            print("through", totals["biconnected"],"graphs",totals["roots"],"roots",flush=True)
    print("atlas through 7, unit and variable positive integer lengths")
    print(*sorted(totals.items()),sep="\n")
    print("PASS",flush=True)


if __name__=="__main__":
    main()
