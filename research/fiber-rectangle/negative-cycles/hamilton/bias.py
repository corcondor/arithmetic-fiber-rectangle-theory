"""Integer and rational checks of biased signs and the matched examples in bias.tex.
No graph package needed. Run with python -B bias.py in this directory.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import cosh, exp, log1p
from phases import basis


def span(rows):
    ans = [0]
    for r in rows:
        ans.extend([y ^ r for y in ans])
    return ans


def difference_basis(tours):
    return basis([x ^ tours[0] for x in tours])


def columns(m, rows):
    return [sum(((z >> e) & 1) << i for i, z in enumerate(rows))
            for e in range(m)]


def masses(m, rows, probs):
    weights = Counter()
    for e, col in enumerate(columns(m, rows)):
        if col:
            weights[col] += probs[e]
    return sorted(weights.values(), reverse=True)


def dual(rows, probs):
    total = 0
    for w in span(rows):
        term = F(1)
        while w:
            lo = w & -w
            term *= 1 - 2 * probs[lo.bit_length() - 1]
            w -= lo
        total += term
    return total / (1 << len(rows))


def primal(rows, probs):
    ans = F(0)
    for x in range(1 << len(probs)):
        if any((x & w).bit_count() & 1 for w in rows):
            continue
        p = F(1)
        for e, q in enumerate(probs):
            p *= q if (x >> e) & 1 else 1 - q
        ans += p
    return ans


def all_subspaces():
    # Unique enumeration by row-reduced echelon bases, all dimensions <=5.
    tested = 0
    for m in range(1, 6):
        for a in range(m + 1):
            for pivots in combinations(range(m), a):
                free = [(i, e) for i, p in enumerate(pivots) for e in range(p+1, m)
                        if e not in pivots]
                for z in range(1 << len(free)):
                    rows = [1 << p for p in pivots]
                    for b, (i, e) in enumerate(free):
                        rows[i] |= ((z >> b) & 1) << e
                    for probs in [[F((e * 3 + m) % 6, 10) for e in range(m)],
                                  [F(1, 7)] * m, [F(1, 2)] * m]:
                        pr = primal(rows, probs)
                        assert dual(rows, probs) == pr
                        v = masses(m, rows, probs)
                        cols = columns(m, rows)
                        assert sum(v) == sum(p for c, p in zip(cols, probs) if c)
                        for k in range(len(v)+1):
                            # With early groups even, requiring all remaining bits
                            # to be zero gives the exact product lower bound.
                            groups = Counter()
                            for c, p in zip(cols, probs):
                                if c:
                                    groups[c] += p
                            tail = set(sorted(groups, key=groups.get, reverse=True)[k:])
                            lower = F(1, 1 << k)
                            for c, p in zip(cols, probs):
                                if c in tail:
                                    lower *= 1-p
                            assert pr >= lower
                        if len(set(probs)) == 1:
                            L = sum(c != 0 for c in cols)
                            p = probs[0]
                            assert (1-p)**L <= pr <= (1+(1-2*p)**L)/2
                        tested += 1
    print("subspace and probability cases", tested, "PASS")


def shifts():
    # All right hand sides of one nonuniform independent model per subspace.
    tested = 0
    for m in range(1, 6):
        for a in range(m+1):
            for pivots in combinations(range(m), a):
                free = [(i, e) for i, p in enumerate(pivots) for e in range(p+1, m)
                        if e not in pivots]
                for z in range(1 << len(free)):
                    rows = [1 << p for p in pivots]
                    for b, (i, e) in enumerate(free):
                        rows[i] |= ((z >> b) & 1) << e
                    v = columns(m, rows)
                    q = [F((3*e + 2*m) % 6, 10) for e in range(m)]
                    weights = Counter()
                    law = Counter({0: F(1)})
                    for col, prob in zip(v, q):
                        if col:
                            weights[col] += prob
                        nxt = Counter()
                        for u, h in law.items():
                            nxt[u] += (1-prob)*h
                            nxt[u ^ col] += prob*h
                        law = nxt
                    assert sum(law.values()) == 1 and law[0] == dual(rows, q)
                    for target in range(1 << a):
                        assert law[target] <= law[0]
                        for c in (F(1, 20), F(1, 5), F(2, 5)):
                            heavy = [e for e in weights if weights[e] >= c]
                            if target not in span(basis(heavy)):
                                assert law[target] <= 2*c
                            else:
                                # Prescribe heavy parities using their minimum
                                # success probability, the rest with no flips.
                                lo = F(1)
                                for e in weights:
                                    odds = F(1)
                                    for col, p in zip(v, q):
                                        if col == e:
                                            if e in heavy:
                                                odds *= 1-2*p
                                            else:
                                                lo *= 1-p
                                    if e in heavy:
                                        lo *= (1-odds)/2
                                assert law[target] >= lo
                        tested += 1
    print("shifted syndrome probabilities", tested, "PASS")


def ring(ts):
    assert len(ts) >= 2 and all(t >= 3 and t % 2 for t in ts)
    edges = []
    terminals = []
    n = 0
    for t in ts:
        def put(x, y):
            edges.append(tuple(sorted((n+x, n+y))))
        terminals.append((n, n+t))
        for i in range(2*t):
            put(i, (i+1) % (2*t))
        for i in range(1, t):
            put(i, 2*t+i-1)
            put(i+t, 2*t+i-1)
        n += 3*t-1
    for j, (_, right) in enumerate(terminals):
        edges.append(tuple(sorted((right, terminals[(j+1) % len(ts)][0]))))
    assert len(set(edges)) == len(edges)
    return n, edges


def tours(n, edges):
    # Independent Hamilton cycle DFS. A vertex of degree 2 must use both edges.
    nbr = [{} for _ in range(n)]
    for e, (u, v) in enumerate(edges):
        nbr[u][v] = nbr[v][u] = 1 << e
    both = [set(w for w in nbr[v] if len(nbr[w]) == 2) for v in range(n)]
    def walk(prev, v, used, mask, first):
        for w, bit in nbr[v].items():
            if w == prev or both[v] - {w, prev}:
                continue
            if not w:
                if (used == (1 << n)-1 and v > first and
                        not both[0] - {v, first}):
                    yield mask | bit
            elif not (used >> w) & 1:
                yield from walk(v, w, used | (1 << w), mask | bit, first)
    for w, bit in nbr[0].items():
        yield from walk(0, w, 1 | (1 << w), bit, w)


def cycle_basis(n, edges):
    tree = [[] for _ in range(n)]
    rows = []
    for e, (a, b) in enumerate(edges):
        seen = {a: 0}
        todo = [a]
        while todo:
            u = todo.pop()
            for v, z in tree[u]:
                if v not in seen:
                    seen[v] = seen[u] ^ z
                    todo.append(v)
        if b in seen:
            rows.append(seen[b] ^ (1 << e))
        else:
            tree[a].append((b, 1 << e))
            tree[b].append((a, 1 << e))
    return rows


def exact_rings():
    for ts in [(3, 3), (3, 5), (3, 7), (5, 5), (3, 3, 3), (3, 5, 7), (3, 3, 3, 3)]:
        n, edges = ring(ts)
        k, T, m = len(ts), sum(ts), len(edges)
        assert n == 3*T-k and m == 4*T-k
        assert Counter(Counter(x for e in edges for x in e).values()) == {2: T-k, 3: 2*T}
        cs = list(tours(n, edges))
        assert len(cs) == len(set(cs)) == 2**k
        rows = difference_basis(cs)
        assert len(rows) == k
        sizes = Counter(columns(m, rows))
        assert sizes.pop(0) == m-2*T
        assert sorted(sizes.values()) == sorted(2*t for t in ts)
        full = cycle_basis(n, edges)
        assert len(full) == m-n+1
        full_sizes = Counter(columns(m, full))
        assert 0 not in full_sizes and max(full_sizes.values()) == k
        assert sorted(full_sizes.values()) == sorted([1]*(2*T)+[2]*(T-k)+[k])
        p = F(1, 10)
        q = F(1)
        for t in ts:
            q *= (1+(1-2*p)**(2*t))/2
        assert q == dual(rows, [p]*m)
        print("t", ts, "n", n, "m", m, "h", len(cs), "a", len(rows),
              "active class sizes", sorted(sizes.values()), "at p=0.1", round(float(q), 10))


def allocation(k, theta):
    # T=k(2k+1) and total number of units, measured above the minimum of three.
    a = k*(k-1)
    x = int(theta*a)
    u, r = divmod(a-x, k-1)
    return [(3+2*x, 1), (3+2*u, k-1-r), (5+2*u, r)]


def probability(k, parts, p):
    assert sum(v*c for v, c in parts) == k*(2*k+1) and sum(c for v, c in parts) == k
    return exp(sum(c*log1p((exp(2*t*log1p(-2*p))-1)/2) for t, c in parts))


def limits():
    for k in [10, 100, 10000, 1000000]:
        T = k*(2*k+1)
        p = F(1, 2*T)
        vals = []
        for theta in [F(0), F(1, 2), F(1)]:
            prob = probability(k, allocation(k, theta), float(p))
            vals.append(round(prob, 8))
            if k >= 10000:
                assert abs(prob-exp(-1)*cosh(float(theta))) < 0.0002
        q = k**(-1.5)
        # Exact endpoint for the diffuse case, and one large group plus k-1 small ones.
        diff = probability(k, [(2*k+1, k)], q)
        heavy = probability(k, allocation(k, F(1)), q)
        print("k", k, "pL=1", vals, "p=k^(-3/2)", round(diff, 8), round(heavy, 8))


if __name__ == "__main__":
    assert __debug__
    all_subspaces()
    shifts()
    exact_rings()
    limits()
    print("PASS")
