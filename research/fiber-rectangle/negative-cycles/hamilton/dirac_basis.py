"""A minimum set of Hamilton cycles testing signs on Dirac graphs.

Python 3.10+, no external dependencies. Vertices are 0,...,n-1, input edges
are unordered pairs. See critical.tex and odd_lift.md for proofs. Run
basis_checks.py and odd_checks.py for tests. No input signing is needed.
"""

from collections import deque
from dataclasses import dataclass
from itertools import combinations, permutations


def edge(u, v):
    return (u, v) if u < v else (v, u)


def pairs(t):
    return zip(t, t[1:] + t[:1])


def rotate(c, x):
    i = c.index(x)
    return c[i:] + c[:i]


def cycle_edges(c):
    return {edge(x, y) for x, y in pairs(c)}


def adjacency(nodes, edges):
    a = {x: set() for x in nodes}
    for x, y in edges:
        a[x].add(y)
        a[y].add(x)
    return a


def components(a, vertices):
    left = set(vertices)
    parts = []
    while left:
        found = set()
        todo = {min(left)}
        while todo:
            x = todo.pop()
            found.add(x)
            todo.update(a[x] & left - found)
        left -= found
        parts.append(found)
    return sorted(parts, key=len)


def separator(a, vertices, size):
    """All cuts used below have bounded size. Bit sets speed up the scan."""
    full = sum(1 << x for x in vertices)
    adj = {x: sum(1 << y for y in a[x] & vertices) for x in vertices}
    for s in combinations(sorted(vertices), size):
        left = full ^ sum(1 << x for x in s)
        todo = left & -left
        while todo:
            b = todo & -todo
            left ^= b
            todo = (todo | adj[b.bit_length() - 1]) & left
        if left:
            return set(s)
    return None


def large_independent(a, vertices, size):
    """In the range size >= n/2-1, each vertex omits at most one candidate."""
    for x in sorted(vertices):
        for tail in combinations(sorted(vertices - a[x] - {x}), size - 1):
            group = set(tail) | {x}
            if all(a[y].isdisjoint(group) for y in tail):
                return group
    return None


def bfs(a, nodes, start, end, avoid=None):
    queue = deque([start])
    parent = {start: None}
    while queue:
        u = queue.popleft()
        if u == end:
            path = []
            while u is not None:
                path.append(u)
                u = parent[u]
            return path[::-1]
        for v in sorted(a[u] & nodes):
            if v not in parent and edge(u, v) != avoid:
                parent[v] = u
                queue.append(v)
    return None


def disjoint_paths(a, vertices, sources, sinks):
    """Two vertex-disjoint paths by a unit-capacity vertex-split network."""
    s, t = -1, -2
    arcs = {(s, 2 * u) for u in sources} | {(2 * u + 1, t) for u in sinks}
    for u in vertices:
        arcs.add((2 * u, 2 * u + 1))
        for v in a[u] & vertices:
            arcs.add((2 * u + 1, 2 * v))
    residual = {z: set() for arc in arcs for z in arc}
    for u, v in arcs:
        residual[u].add(v)
    for _ in range(2):
        parent = {s: None}
        todo = deque([s])
        while todo:
            u = todo.popleft()
            for v in sorted(residual[u]):
                if v not in parent:
                    parent[v] = u
                    todo.append(v)
        v = t
        while v != s:
            u = parent[v]
            residual[u].remove(v)
            residual[v].add(u)
            v = u
    nxt = {u: v for u, v in arcs if u != s and v not in residual[u]}
    paths = []
    for x in sources:
        path = []
        z = 2 * x
        while z != t:
            path.append(z // 2)
            z = nxt[nxt[z]]
        paths.append(path)
    return paths


def close_dense(a, side, start=None, end=None, interior=()):
    """Undo degree-sum closure on a cycle, a path, or the paths of Section 8.

    For the last application start,end and interior are outside 'side'.
    Leave cut-to-cut edges absent except the artificial mark.
    """
    external = start is not None and start not in side
    mark = edge(start, end) if start is not None else None
    cut = [start, *interior, end] if external else []
    nodes = side | set(cut)
    n = len(nodes)
    old = {x: a[x] & nodes for x in nodes}
    if external:
        for x in cut:
            old[x] &= side
    if mark:
        old[start].add(end)
        old[end].add(start)
    added = []
    for x, y in combinations(sorted(side), 2):
        if y not in old[x]:
            assert len(old[x]) + len(old[y]) >= n + int(mark is not None)
            old[x].add(y)
            old[y].add(x)
            added.append((x, y))
    if external:
        for x in cut:
            for y in sorted(side - old[x]):
                if len(old[x]) + len(old[y]) >= n + 1:
                    old[x].add(y)
                    old[y].add(x)
                    added.append((x, y))
        # At most one restricted cut vertex. Reserve its neighbours
        # first. Keep one extra vertex for each gap if a list must grow.
        slots = [[] for _ in range(len(cut) - 1)]
        left = set(side)
        for i, x in enumerate(cut):
            if side <= old[x]:
                continue
            for j in (i - 1, i):
                if 0 <= j < len(slots):
                    y = min(left & old[x])
                    slots[j].append(y)
                    left.remove(y)
        for row in slots:
            if not row:
                row.append(min(left))
                left.remove(row[0])
        if side <= old[cut[0]]:
            slots[0][:0] = sorted(left)
        else:
            slots[-1].extend(sorted(left))
        c = [start]
        for row, v in zip(slots, cut[1:]):
            c.extend(row + [v])
    elif mark:
        c = [start, *sorted(side - {start, end}), end]
    else:
        c = sorted(side)
    for x, y in reversed(added):
        old[x].remove(y)
        old[y].remove(x)
        ix, iy = c.index(x), c.index(y)
        if (ix - iy) % n not in (1, n - 1):
            continue
        c = rotate(c, x)
        if c[1] == y:
            c = [x] + c[:0:-1]
        z = next(
            i
            for i in range(1, n - 2)
            if c[i + 1] in old[x] and c[i] in old[y] and edge(c[i], c[i + 1]) != mark
        )
        c = c[: z + 1] + c[z + 1 :][::-1]
    if mark:
        c = rotate(c, start)
        if c[1] == end:
            c = [start] + c[:0:-1]
        assert c[-1] == end
    return c


def detour(a, outside, c, marks):
    """Find one improvement of a marked cycle. No longest-cycle oracle."""
    for r in components(a, outside):
        if len(r) < 2:
            continue
        at = [v for v in c if a[v] & r]
        ring = None
        if len(r) >= 3 and all(2 * len(a[v] & r) >= len(r) for v in r):
            ring = close_dense(a, r)
        for x, y in pairs(at):
            p = rotate(c, x)
            j = p.index(y)
            if any(edge(p[i], p[i + 1]) in marks for i in range(j)):
                continue
            for u in sorted(a[x] & r):
                for v in sorted(a[y] & r):
                    ways = [bfs(a, r, u, v)]
                    if u != v:
                        ways.append(bfs(a, r, u, v, edge(u, v)))
                        if ring:
                            w = rotate(ring, u)
                            h = w.index(v)
                            ways.extend((w[: h + 1], [u] + w[: h - 1 : -1]))
                    for path in ways:
                        if path and len(path) + 1 > j:
                            return [x] + path + p[j:]

    # Insertion, or joining the tails through x and the heads directly.
    for x in sorted(outside):
        idx = [i for i, (u, v) in enumerate(pairs(c)) if u in a[x] and edge(u, v) not in marks]
        for i in idx:
            if c[(i + 1) % len(c)] in a[x]:
                return c[: i + 1] + [x] + c[i + 1 :]
        for i, j in combinations(idx, 2):
            if c[i + 1] in a[c[(j + 1) % len(c)]]:
                return c[: i + 1] + [x] + c[i + 1 : j + 1][::-1] + c[j + 1 :]

    for x, y in permutations(sorted(outside), 2):
        for first in c:
            p = rotate(c, first)
            b, d, e, f = p[:4]
            if (
                edge(b, d) not in marks
                and edge(e, f) not in marks
                and {b, e} <= a[x]
                and {d, f} <= a[y]
            ):
                return [b, x, e, d, y] + p[4:]
    return None


def marked_cycle(a, nodes, marks):
    """Section 11. A single mark may be a virtual edge."""
    if len(marks) == 1:
        x, y = next(iter(marks))
        c = bfs(a, nodes, x, y, edge(x, y))
    else:
        p, q = sorted(marks)
        meet = set(p) & set(q)
        if meet:
            (b,) = meet
            x, y = sorted((set(p) | set(q)) - meet)
            c = [b] + bfs(a, nodes - {b}, x, y, edge(x, y))
        else:
            left, right = disjoint_paths(a, nodes, p, q)
            c = left + right[::-1]
    while True:
        assert len(c) == len(set(c)) and set(c) <= nodes
        assert marks <= cycle_edges(c)
        assert all(v in a[u] for u, v in cycle_edges(c) - marks)
        missed = nodes - set(c)
        if not missed:
            return c, set()
        longer = detour(a, missed, c, marks)
        if longer is None:
            ends = {x for e in marks for x in e}
            assert all((ends | missed) - {z} <= a[z] for z in missed)
            return c, missed
        assert len(longer) > len(c)
        c = longer


def insert(c, x, y, interior):
    for i, (u, v) in enumerate(pairs(c)):
        if edge(u, v) == edge(x, y):
            return c[: i + 1] + (interior if u == x else interior[::-1]) + c[i + 1 :]
    raise AssertionError("missing edge")


def fill_last(a, c, *missing):
    for x in missing:
        i = next(i for i, (u, v) in enumerate(pairs(c)) if {u, v} <= a[x])
        c = c[: i + 1] + [x] + c[i + 1 :]
    return c


def marked_path(a, nodes, x, y):
    c, missed = marked_cycle(a, nodes, {edge(x, y)})
    if missed:
        return None
    c = rotate(c, x)
    return [x] + c[:0:-1] if c[1] == y else c


def initial_cases(a, nodes, half, cut):
    if half:
        # A rectangle basis on the complete crossing graph.
        if len(nodes) == 4:
            x, y = sorted(half)
            z, t = sorted(nodes - half)
            yield [x, z, y, t]
            return
        i, *ii = sorted(half)
        p, *pp = sorted(nodes - half)
        for j in ii:
            for q in pp:
                z, *zz = sorted(nodes - half - {p, q})
                x, *xx = sorted(half - {i, j})
                tail = [p, x]
                for u, v in zip(zz, xx):
                    tail.extend((u, v))
                yield [i, z, j] + tail + [q]
                yield [j, z, i] + tail + [q]
    else:
        x, y = sorted(cut)
        sides = components(a, nodes - cut)
        for side, fixed in permutations(sides):
            for length in (1, 3):
                for prefix in permutations(sorted(side), length):
                    rest = sorted(side - set(prefix))
                    path = rest + list(prefix) if length == 1 else list(prefix) + rest
                    yield [x, *path, y, *sorted(fixed)]


def weave(a, blocks, rows):
    """Assign distinct rows to gaps by bipartite augmenting paths."""
    rows = set(rows)
    assert len(rows) == len(blocks) >= 4

    def gaps():
        return [sorted(rows & a[left[-1]] & a[right[0]]) for left, right in pairs(blocks)]

    allowed = gaps()
    if [] in allowed:
        i = allowed.index([])
        j, h = (i + 1) % len(rows), (i + 2) % len(rows)
        blocks[j], blocks[h] = blocks[h], blocks[j]
        allowed = gaps()
    owner = {}

    def augment(gap, seen):
        for row in allowed[gap]:
            if row in seen:
                continue
            seen.add(row)
            if row not in owner or augment(owner[row], seen):
                owner[row] = gap
                return True
        return False

    for i in range(len(rows)):
        if not augment(i, set()):
            raise AssertionError("Hall condition failed")
    where = {i: row for row, i in owner.items()}
    return [v for i, b in enumerate(blocks) for v in b + [where[i]]]


def two_edges(y, e, f):
    both = set(e) & set(f)
    if not both:
        blocks = [list(e), list(f)]
    else:
        (b,) = both
        u, v = sorted(set(e) ^ set(f))
        blocks = [[u, b, v]]
    return blocks + [[w] for w in sorted(y - set(e) - set(f))]


def near_half(a, nodes, rows):
    """Section 10. Use two internal edges and row comparisons."""
    y = nodes - rows
    edges = [(u, v) for u, v in combinations(sorted(y), 2) if v in a[u]]
    # Comparing every row pair also covers columns missing the first row.
    for i, j in combinations(sorted(rows), 2):
        common = a[i] & a[j] & y
        rest = rows - {i, j}
        h = next((v for v in sorted(y) if len(a[v] & rest) < 2), None)
        e, f = next(
            (e, f)
            for e, f in combinations(edges, 2)
            if set(e).isdisjoint(f) and (h is None or h in e or h in f)
        )
        matching = two_edges(y, e, f)
        zero = h is not None and not a[h] & rest
        blocks = matching
        if zero:
            u, v = sorted(a[h] & y)[:2]
            blocks = two_edges(y, (u, h), (h, v))

        def glue(parts, x, z, c):
            bx = next(b for b in parts if x in b)
            bz = next(b for b in parts if z in b)
            left = bx if bx[-1] == x else bx[::-1]
            right = bz if bz[0] == z else bz[::-1]
            joined = left + [i, c, j] + right
            extra = [b for b in parts if b != bx and b != bz and b != [c]]
            p = weave(a, [joined] + extra, rest)
            yield p
            yield [j if v == i else i if v == j else v for v in p]

        # One spanning tree on eligible ends for each of two singleton choices.
        singles = [b[0] for b in blocks if len(b) == 1 and b[0] in common]
        for c in singles[:2]:
            eligible = [v for b in blocks for v in sorted({b[0], b[-1]} & common - {c})]
            first = eligible[0]
            group = next(b for b in blocks if first in b)
            other = next(v for v in eligible if v not in group)
            for z in eligible[1:]:
                yield from glue(blocks, first if z not in group else other, z, c)
        if zero and h in common:
            z, c = [b[0] for b in matching if len(b) == 1 and b[0] in common][:2]
            yield from glue(matching, h, z, c)

    h = next((v for v in sorted(y) if len(a[v] & rows) == 1), None)
    base = [e for e in edges if h is None or h in e][:3]
    for p, q in combinations(base, 2):
        yield weave(a, two_edges(y, p, q), rows)
    for q in edges:
        if q not in base:
            yield weave(a, two_edges(y, base[0], q), rows)


def unequal_cut(a, cut, left, right):
    """The smaller component is a clique completely joined to the cut."""
    ring = close_dense(a, right)
    opts = {}

    def brackets(path):
        for p in sorted(a[path[0]] & cut):
            for q in sorted(a[path[-1]] & cut - {p}):
                yield p, q

    def complete(path, p, q, prescribed=None, omit=None):
        active = cut - {p, q, omit}
        for mid in permutations(sorted(active)):
            order = [q, *mid, p]
            if not prescribed or prescribed[0] in cycle_edges(order) - {edge(p, q)}:
                # When only two cut vertices remain the single gap is unrestricted.
                break
        else:
            raise AssertionError("incompatible gaps")
        lists = [None] * (len(order) - 1)
        rest = set(left)
        if prescribed:
            uv, entries = prescribed
            i = next(i for i, (u, v) in enumerate(zip(order, order[1:])) if edge(u, v) == uv)
            lists[i] = list(entries)
            rest -= set(entries)
        free = [i for i, b in enumerate(lists) if b is None]
        for i in free:
            x = min(rest)
            lists[i] = [x]
            rest.remove(x)
        lists[free[-1]].extend(sorted(rest))
        out = [p, *path, q]
        for seq, v in zip(lists, order[1:]):
            out.extend(seq + [v])
        return out[:-1]

    def witness(path):
        for p, q in brackets(path):
            opts.setdefault(edge(p, q), (path, p, q))
            yield complete(path, p, q)

    for x in ring:
        path = rotate(ring, x)
        yield from witness(path)
        if right - {path[-1]} <= a[path[-1]]:
            for i in range(1, len(path) - 1):
                yield from witness(path[:i] + path[i:][::-1])
    assert len(opts) >= 2
    for gap in combinations(sorted(cut), 2):
        arg = next(info for uv, info in opts.items() if uv != gap)
        for uv in permutations(sorted(left), 2):
            yield complete(*arg, (gap, uv))
        if gap[1] in a[gap[0]]:
            yield complete(*arg, (gap, ()))
    if len(left) > len(cut):
        for uvw in permutations(sorted(left), 3):
            yield complete(*arg, (gap, uvw))

    if all(not (cut & a[x] & a[y]) for x, y in pairs(ring)):
        ring = sorted(ring, key=lambda x: sorted(cut & a[x]))
    x, y = next((x, y) for x, y in pairs(ring) if cut & a[x] & a[y])
    z = min(cut & a[x] & a[y])
    for u in ring:
        path = rotate(ring, u)
        yield from witness(path)
        if edge(path[0], path[-1]) == edge(x, y):
            continue
        for p, q in brackets(path):
            if z not in (p, q):
                yield complete(insert(path, x, y, [z]), p, q, omit=z)
                break
    for x, y in combinations(ring, 2):
        if y not in a[x]:
            continue
        path = rotate(ring, x)
        i = path.index(y)
        if 1 < i < len(path) - 1:
            # Delete the two outgoing edges and join x to y.
            yield from witness(path[1 : i + 1] + [x] + path[:i:-1])


def equal_cut(a, cut, sides):
    """Sections 8-9. Compare path sums and move an interior cut vertex."""
    for left, right in permutations(sides):
        scarce = [p for p in cut if len(a[p] & right) <= 1]
        p = scarce[0] if scarce else max(sorted(cut), key=lambda x: len(a[x] & left))
        starts = a[p] & left
        back = {q: close_dense(a, right, q, p, sorted(cut - {p, q})) for q in sorted(cut - {p})}

        def test(path, all_ends=False):
            for q in sorted(a[path[-1]] & cut - {p}):
                yield [p] + path + back[q][:-1]
                if not all_ends:
                    break

        for x in sorted(starts):
            for y in sorted(left - {x}):
                yield from test(close_dense(a, left, x, y), True)
            # Each path on the remaining vertices gives the two cuts of
            # a tour at x.
            if len(left) == 5:
                ring = close_dense(a, left - {x})
                paths = [rotate(ring, v) for v in ring]
            else:
                paths = (
                    close_dense(a, left - {x}, u, v)
                    for u, v in combinations(sorted(a[x] & left), 2)
                )
            for path in paths:
                if {path[0], path[-1]} <= a[x]:
                    yield from test([x] + path)
                    yield from test([x] + path[::-1])
        for u, v in combinations(sorted(left - starts), 2):
            if u not in a[v]:
                continue
            for w in sorted(starts & a[u] & a[v]):
                rem = left - {v, w}
                if len(rem) >= 5:
                    prefix = close_dense(a, rem, min(starts - {w}), u)
                else:
                    prefix = next(
                        (
                            list(t) + [u]
                            for t in permutations(sorted(rem - {u}))
                            if t[0] in starts and all(j in a[i] for i, j in zip(t, t[1:] + (u,)))
                        ),
                        None,
                    )
                    if not prefix:
                        continue
                yield from test(prefix + [v, w])
                yield from test(prefix + [w, v])
                break
            else:
                raise AssertionError("missing comparison")

    left, right = sides

    def combine(p, q, t):
        free = sorted(cut - {p, q, t})
        for mask in range(1 << len(free)):
            lhs = [v for i, v in enumerate(free) if mask >> i & 1]
            rhs = sorted(set(free) - set(lhs))
            if any(len(a[v] & left) < 2 for v in lhs) or any(len(a[v] & right) < 2 for v in rhs):
                continue
            first = close_dense(a, left, p, q, lhs)
            second = close_dense(a, right, t, p, rhs)
            yield first + second[int(q == t) : -1]

    for p, q in combinations(sorted(cut), 2):
        yield from combine(p, q, q)
        if q in a[p]:
            yield from combine(min(cut - {p, q}), p, q)


def triangles(a, nodes, v, e, f):
    c, missing = marked_cycle(a, nodes - {v}, {e, f})
    if not missing:
        for p, q in (e, f):
            yield insert(c, p, q, [v])
        return
    common = set(e) & set(f)
    extra = sorted(missing)
    z = extra[0]
    if common:
        (b,) = common
        for left, right in ((e, f), (f, e)):
            (x,) = set(left) - {b}
            changed = insert(c, b, x, extra)
            yield insert(changed, b, z, [v])
            yield insert(changed, *right, [v])
    else:
        # Only adjacent pairs occur in these three recursive calls.
        chain = [e, edge(e[0], z), edge(f[0], z), f]
        for left, right in zip(chain, chain[1:]):
            yield from triangles(a, nodes, v, left, right)


def matched_cliques(a, nodes):
    for x in sorted(nodes):
        for y in sorted(a[x]):
            if a[x] & a[y]:
                continue
            left = (a[x] - {y}) | {x}
            right = nodes - left
            if not all(
                group - {u} <= a[u] and len(a[u] - group) == 1
                for group in (left, right)
                for u in group
            ):
                continue
            link = {u: min(a[u] & right) for u in left}
            for p, q in combinations(sorted(left), 2):
                yield [
                    p,
                    *sorted(left - {p, q}),
                    q,
                    link[q],
                    *sorted(right - {link[p], link[q]}),
                    link[p],
                ]
            p, q, r, s, *rest = sorted(left)
            yield [
                p,
                *rest,
                q,
                link[q],
                *[link[z] for z in rest],
                link[r],
                r,
                s,
                link[s],
                link[p],
            ]
            return


def pentagon_path(a, nodes, x, y):
    cut = separator(a, nodes, 2)
    if cut is None:
        path = marked_path(a, nodes, x, y)
        assert path
        return path
    left, right = components(a, nodes - cut)
    if x in right and y not in right:
        x, y = y, x
    assert y in right
    if x in right:
        path = close_dense(a, right, x, y)
        q = min(a[path[1]] & cut)
        return [x, min(cut - {q}), *sorted(left), q] + path[1:]
    if x in cut:
        q = min(cut - {x})
        prefix = [x, *sorted(left), q]
    else:
        q = next(v for v in sorted(cut) if a[v] & right - {y})
        prefix = [x, min(cut - {q}), *sorted(left - {x}), q]
    return prefix + close_dense(a, right, min(a[q] & right - {y}), y)


def short_cycle(a, nodes, c):
    if len(c) == 3:
        return
    for i, j in combinations(range(len(c)), 2):
        if j - i in (1, len(c) - 1):
            continue
        if c[j] in a[c[i]]:
            yield from short_cycle(a, nodes, c[i : j + 1])
            yield from short_cycle(a, nodes, c[: i + 1] + c[j:])
            return
    if len(c) == 4:
        x, b, y, d = c
        path = marked_path(a, nodes - {b, d}, x, y)
        if path:
            yield fill_last(a, path + [b], d)
            yield fill_last(a, path + [d], b)
        return
    assert len(c) == 5
    for u in c:
        x, b, y, d, e = rotate(c, u)
        outside = (a[b] & a[d] & a[e]) - set(c)
        if outside:
            z = min(outside)
            yield from short_cycle(a, nodes, [z, b, y, d])
            yield from short_cycle(a, nodes, [z, e, x, b])
            return
    path = pentagon_path(a, nodes - {b, d, e}, x, y)
    if path[0] != x:
        path.reverse()
    yield fill_last(a, path + [b], d, e)
    yield fill_last(a, path + [d, e], b)


def highly_connected(a, nodes):
    """Sections 11-14. Insertions at marked edges and short cycles."""
    for v in sorted(nodes):
        opp = [(x, y) for x, y in combinations(sorted(a[v]), 2) if y in a[x]]
        for other in opp[1:]:
            yield from triangles(a, nodes, v, opp[0], other)
    for u, v in combinations(sorted(nodes), 2):
        common = sorted(a[u] & a[v])
        if len(common) < 3 or (v in a[u] and common):
            continue
        for x, y in combinations(common[:3], 2):
            path = marked_path(a, nodes - {u, v}, x, y)
            if path:
                yield fill_last(a, path + [u], v)
                yield fill_last(a, path + [v], u)
    yield from matched_cliques(a, nodes)
    # Fundamental cycles in a breadth-first tree rooted at zero.
    branches = {0: [0]}
    for v in sorted(nodes - {0}):
        branches[v] = [0, v] if v in a[0] else [0, min(a[0] & a[v]), v]
    for u, v in combinations(sorted(nodes), 2):
        if v not in a[u]:
            continue
        p, q = branches[u], branches[v]
        while len(p) >= 2 and len(q) >= 2 and p[1] == q[1]:
            p, q = p[1:], q[1:]
        c = p[::-1] + q[1:]
        if len(c) > 3:
            yield from short_cycle(a, nodes, c)


def small_order(a, nodes):
    """Used only through order 12. Spread attempts over distinct prefixes."""

    def paths(start, left, prefix):
        if not left:
            if prefix[-1] in a[0] and prefix[-1] > start:
                yield prefix
            return
        if not any(x > start for x in a[0] & left):
            return
        for x in sorted(a[prefix[-1]] & left):
            yield from paths(start, left - {x}, prefix + [x])

    for u in sorted(a[0]):
        for v in sorted(a[u] - {0}):
            for w in sorted(a[v] - {0, u}):
                p = next(paths(u, nodes - {0, u, v, w}, [0, u, v, w]), None)
                if p:
                    yield p
    for u in sorted(a[0]):
        yield from paths(u, nodes - {0, u}, [0, u])


def odd_blocks(a, nodes, rows):
    """Fix one internal edge in the larger part. Swap two rows around a singleton."""
    i, *others = sorted(rows)
    cols = nodes - rows
    inside = [(x, y) for x, y in combinations(sorted(cols), 2) if y in a[x]]
    p, q = inside[0]
    # In a p-to-q alternating path, two rows around z can be exchanged.
    # Use a fixed column u different from p and q so every required pair fits.
    u = min(cols - {p, q})
    for v in sorted(cols - {u}):
        z = min(cols - {p, q, u, v})
        x, y = (v, u) if v == p else (u, v)
        middle = sorted(cols - {p, q, x, y, z})
        # Place the segment last if y=q and first otherwise.
        before = ([] if x == p else [p]) + (middle if y == q else [])
        after = [] if y == q else middle + [q]
        order = before + [x, z, y] + after
        assert order[0] == p and order[-1] == q and set(order) == cols
        for j in others:
            gap = order.index(x)
            rest = [t for t in others if t != j]
            for r, s in ((i, j), (j, i)):
                gaps = rest[:gap] + [r, s] + rest[gap:]
                yield [val for pair in zip(order, gaps) for val in pair] + [q]
    for p, q in inside:
        order = [p] + sorted(cols - {p, q})
        yield [val for pair in zip(order, sorted(rows)) for val in pair] + [q]


def odd_three_cut(nodes, cut, side, v):
    """All insertion costs touching the smaller remaining clique are equal."""
    s, t, u = sorted(cut)
    b, *rest = sorted(nodes - cut - side)
    # The paths on the clique beginning x,y,z compare consecutive edges.
    for x, y, z in permutations(sorted(side - {v}), 3):
        c = [s, x, y, z] + sorted(side - {v, x, y, z}) + [t, b, u] + rest
        yield insert(c, x, y, [v])
        yield insert(c, y, z, [v])
    # Each link from the cut can be followed by an internal edge.
    for s in sorted(cut):
        t, u = sorted(cut - {s})
        for x in sorted(side - {v}):
            order = [x] + sorted(side - {v, x})
            c = [s] + order + [t, b, u] + rest
            yield insert(c, s, x, [v])
            yield insert(c, x, order[1], [v])


def odd_lift(a, nodes, cut):
    """Delete one vertex, compare its insertion costs and lift an even list."""
    if cut:
        side = components(a, nodes - cut)[0]
        v = min(side)
    else:
        v = min(nodes)
    h = nodes - {v}
    three = cut and len(cut) == 3
    if three:
        yield from odd_three_cut(nodes, cut, side, v)
    else:
        marks = [e for e in combinations(sorted(a[v]), 2) if e[1] in a[e[0]]]
        for other in marks[1:]:
            yield from triangles(a, nodes, v, marks[0], other)

    # Renumber H to use the even-order algorithm. No recursive odd-order call.
    names = sorted(h)
    sub = [(i, j) for i, j in combinations(range(len(h)), 2) if names[j] in a[names[i]]]
    base = certificate(len(h), sub)
    assert len(base.differences) == len(sub) - len(h)
    for tour in base.tests:
        c = [names[x] for x in tour]
        if three:
            x = min(side - {v})
            yield insert(c, x, c[(c.index(x) + 1) % len(c)], [v])
        else:
            yield fill_last(a, c, v)

    # Fix one endpoint and compare endings. The last path fixes the common sign.
    x, y, *rest = sorted(a[v])
    for p, q in [(x, y), *((x, z) for z in rest), (y, rest[0])]:
        path = marked_path(a, h, p, q)
        assert path and path[0] == p and path[-1] == q
        yield [v] + path


def odd_candidates(a, nodes, m):
    n = len(nodes)
    if n <= 11:
        return "odd-small", m - n, small_order(a, nodes)
    rows = large_independent(a, nodes, n // 2)
    if rows:
        return "odd-blocks", m - n, odd_blocks(a, nodes, rows)
    cut = separator(a, nodes, 3) or separator(a, nodes, 4)
    kind = f"odd-cut{len(cut)}" if cut else "odd-high"
    return kind, m - n, odd_lift(a, nodes, cut)


def candidates(a, nodes, m):
    """Return the case, expected rank and a generator of actual tours."""
    n, k = len(nodes), len(nodes) // 2
    if n % 2:
        return odd_candidates(a, nodes, m)
    half = large_independent(a, nodes, k)
    if half:
        return "half", 0 if k == 2 else (k - 1) ** 2, initial_cases(a, nodes, half, None)
    cut = separator(a, nodes, 2)
    if cut:
        return "cut", k * k - k - 4, initial_cases(a, nodes, None, cut)
    if n == 6 and m == 9:
        return "prism", 2, small_order(a, nodes)
    if n <= 12:
        return "small", m - n, small_order(a, nodes)
    for s in (3, 4):
        cut = separator(a, nodes, s)
        if cut:
            sides = components(a, nodes - cut)
            if len(sides[0]) == len(sides[1]):
                return "equal", m - n, equal_cut(a, cut, sides)
            return "unequal", m - n, unequal_cut(a, cut, *sides)
    near = large_independent(a, nodes, k - 1)
    if near:
        return "near", m - n, near_half(a, nodes, near)
    return "high", m - n, highly_connected(a, nodes)


def reduce_row(pivots, row, coefficients=0):
    while row:
        i = row.bit_length() - 1
        if i not in pivots:
            pivots[i] = row, coefficients
            return True
        mask, support = pivots[i]
        row ^= mask
        coefficients ^= support
    return False


def toggle_masks(rows, m):
    """Solve the independent linear systems simultaneously, one per unit RHS."""
    pivots = {}
    for j, row in enumerate(rows):
        if not reduce_row(pivots, row, 1 << j):
            raise ValueError("dependent rows")
    cols = [0] * m
    for p, (mask, rhs) in sorted(pivots.items()):
        for i in range(p):
            if mask >> i & 1:
                rhs ^= cols[i]
        cols[p] = rhs
    return tuple(
        sum(1 << i for i, flags in enumerate(cols) if flags >> j & 1) for j in range(len(rows))
    )


@dataclass(frozen=True)
class Certificate:
    """All masks use the edge positions in the sorted tuple edges."""

    family: str
    edges: tuple
    tests: tuple
    differences: tuple
    # Absolute tour signs needed for a yes/no decision, if one can use
    # the theorem that in certain families all-negative is impossible.
    decision: tuple

    def dual(self):
        """Edge-set masks toggling exactly one comparison each."""
        return toggle_masks(self.differences, len(self.edges))

    def witnesses(self, negative):
        """Return a positive and a negative tour, or None on constant sign."""
        minus = {edge(x, y) for x, y in negative}
        if not minus <= set(self.edges):
            raise ValueError("sign on absent edge")
        found = {}
        for c in self.tests:
            parity = len(minus & cycle_edges(c)) % 2
            found.setdefault(parity, c)
            if len(found) == 2:
                return found[0], found[1]
        return None


def certificate(n, edges, *, exhaust=False):
    """Return an affine basis of tours and a minimum absolute decision set.

    With exhaust=True use all generated structural comparisons at the
    top level as a diagnostic. Small orders use bounded search.
    """
    if n < 3:
        raise ValueError("an order of at least three is required")
    nodes = set(range(n))
    edges = tuple(sorted({edge(x, y) for x, y in edges}))
    if any(not (0 <= x < y < n) for x, y in edges):
        raise ValueError("vertices must be 0,...,n-1 with no loops")
    a = adjacency(nodes, edges)
    if any(2 * len(v) < n for v in a.values()):
        raise ValueError("minimum degree below half the order")
    kind, target, gen = candidates(a, nodes, len(edges))
    code = {e: 1 << i for i, e in enumerate(edges)}
    tests, masks, rows = [], [], []
    pivots = {}
    for c in gen:
        if len(c) != n or set(c) != nodes:
            raise AssertionError(("invalid tour", kind, c))
        mask = sum(code[edge(x, y)] for x, y in pairs(c))
        if not tests or reduce_row(pivots, masks[0] ^ mask):
            if tests:
                rows.append(masks[0] ^ mask)
            tests.append(tuple(c))
            masks.append(mask)
        if len(rows) == target and (not exhaust or kind in ("small", "odd-small", "prism")):
            break
    if len(tests) != target + 1:
        raise AssertionError(("rank", kind, len(rows), target))
    absolute = []
    pivots = {}
    if target:
        for c, mask in zip(tests, masks):
            if reduce_row(pivots, mask):
                absolute.append(c)
        assert len(absolute) == target + int(n % 2 or kind == "cut")
    return Certificate(kind, edges, tuple(tests), tuple(rows), tuple(absolute))
