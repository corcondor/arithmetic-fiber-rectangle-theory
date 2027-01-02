"""Orbit algebras, signed-cycle packs and the Hamiltonian matching graph.
Python 3.10+. Run with assertions enabled, next to rect_orders.py.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, combinations, product
from math import factorial, perm, prod
from random import Random

from rect_orders import pairings, number, reduce_rows


def types(m, cap=None):
    yield ()
    for a in range(2, min(m, cap or m)+1):
        for b in types(m-a, a):
            yield (a,)+b


def shape(M, N):
    # Components of the union, omitting common edges.
    adj = {a: b for e in M for a, b in (e, e[::-1])}
    other = {a: b for e in N for a, b in (e, e[::-1])}
    seen, out = set(), []
    for a, b in M:
        if a in seen or other[a] == b:
            continue
        x, d = a, 0
        while x not in seen:
            seen.update((x, adj[x]))
            x = other[adj[x]]
            d += 1
        out.append(d)
    return tuple(sorted(out, reverse=True))


def valency(host, m, w):
    c = Counter(w)
    y = perm(m, sum(w)) // prod(k**v*factorial(v) for k, v in c.items())
    return y*(2**(sum(w)-len(w)) if host == "K" else 1)


def delta(host, m, w, u):
    # Entry of the sum of disjoint projector products on relation u.
    a, b = Counter(w), Counter(u)
    if b-a:
        return Q(0)
    t = tuple((a-b).elements())
    return Q((-1)**len(u)*valency(host, m-sum(u), t), 2**len(w))


def orbit_data(host, m):
    L = list(pairings(host, m))
    R = [shape(L[0], x) for x in L]
    parts = list(types(m))
    val = Counter(R)
    assert val == {w: valency(host, m, w) for w in parts}
    assert len(parts) == len(set(parts))
    # Action of single-orbit matrices on functions constant on basepoint orbits.
    W = {d: {} for d in range(2, m+1)}
    for u in parts:
        M = L[R.index(u)]
        tmp = Counter((shape(M, x), y) for x, y in zip(L, R))
        for d in W:
            W[d][u] = {y: tmp[(d,), y] for y in parts}
    for u in parts:
        for v in parts:
            for d in W:
                assert val[u]*W[d][u][v] == val[v]*W[d][v][u]

    def action(z, d):
        return {u: sum(W[d][u][v]*z.get(v, 0) for v in parts) for u in parts}

    def powers(a):
        z = {(): 1}
        yield z
        for j in range(1, len(parts)):
            v = {d: action(z, d) for d in W if a or d == 2}
            z = {u: sum(a**(d-2)*v[d][u] for d in v) for u in parts}
            yield {u: t for u, t in z.items() if t}

    def rank(a):
        return reduce_rows([{u: x % 1009 for u, x in row.items() if x % 1009}
                            for row in powers(a)])

    p = rank(0)
    # Integer identities for the transposition operator.
    x = {(): 1}
    def guess(w):
        w = w+(1,)*(m-sum(w))
        if host == "B":
            return sum(b*(b+1)//2-(i+1)*b for i, b in enumerate(w))
        return sum(b*(b-i-1) for i, b in enumerate(w))
    roots = sorted(set(map(guess, parts)))
    for c in roots:
        y = action(x, 2)
        x = {u: y[u]-c*x.get(u, 0) for u in parts}
    assert not any(x.values()) and len(roots) == p
    if m >= 4:
        print(host, m, "single-swap roots", roots)
    a = next(b for b in range(2, 20) if rank(b) == len(parts))
    print(host, m, "orbits", len(parts), "rank single swaps mod 1009", p,
          "full rank with cycle weights base", a)
    return parts, L, R, val, W


def counts(G, n):
    # Direct simple circles by starting at the smallest vertex. Index bad
    # circles by their vertex set and length. Then multiply on disjoint sets.
    neg = Counter()
    adj = [set() for _ in range(n)]
    for a, b in G:
        adj[a].add(b)
        adj[b].add(a)

    def rec(r, path, mask, sign):
        tail = path[-1]
        if len(path) >= 3 and r in adj[tail] and path[1] < tail:
            if sign*G[r, tail] < 0:
                neg[mask] += 1
        for y in adj[tail]:
            if y > r and not mask >> y & 1:
                rec(r, path+(y,), mask | (1 << y), sign*G[tuple(sorted((tail, y)))])
    for r in range(n):
        rec(r, (r,), 1 << r, 1)
    U = Counter({(0, ()): 1})
    for mask, times in neg.items():
        tmp = Counter()
        for (used, w), count in U.items():
            if not mask & used:
                v = tuple(sorted(w+(mask.bit_count(),), reverse=True))
                tmp[mask | used, v] += times*count
        U.update(tmp)
    by_type = Counter()
    for (mask, w), y in U.items():
        by_type[w] += y
    return U, by_type


def moment_test(host, m, data, rng):
    parts, L, R, val, W = data
    edges = sorted({e for M in L for e in M})
    for j in range(3):
        G = {e: rng.choice((-1, 1)) for e in edges}
        _, d = counts(G, 2*m)
        f = [prod(G[e] for e in M) for M in L]
        A = Counter()
        for M, x in zip(L, f):
            for N, y in zip(L, f):
                A[shape(M, N)] += x*y
        for w in parts:
            hit = sum(delta(host, m, w, u)*A[u] for u in parts)
            expected = 2**len(w)*number(host, m-sum(w))*d[tuple(2*b for b in w)]
            assert hit == expected
        if m == 4:
            inversion(host, L, f, d, parts, val, W)
        if j == 0:
            print(host, m, "circle counts in type order", parts,
                  [d[tuple(2*b for b in w)] for w in parts])
    print(host, m, "all disjoint projectors verified on three signings")

def inversion(host, L, f, counts, parts, val, W):
    # Compute energy coefficients from eigenvector perturbation, then invert
    # the rank-one equation. Here T = (v I - A_2)/2.
    n, q, v = len(L), len(parts), val[2,]
    neigh = [[j for j, N in enumerate(L) if shape(M, N) == (2,)] for M in L]
    def apply(x):
        return [(v*x[i]-sum(x[j] for j in row))/2 for i, row in enumerate(neigh)]
    psi = list(map(Q, f))
    u = [psi]
    E = [Q(0)]
    for r in range(1, q):
        y = apply(u[-1])
        E.append(sum(a*b for a, b in zip(psi, y))/n)
        ur = [sum(E[j]*u[r-j][i] for j in range(1, r+1))-y[i] for i in range(n)]
        assert not sum(a*b for a, b in zip(psi, ur))
        u.append(ur)
    # D[j,r] is the coefficient of g^r in (1-E)^(-j).
    D = [[Q(1)]+[Q(0)]*(q-1) for _ in range(q)]
    for j in range(1, q):
        for r in range(1, q):
            D[j][r] = D[j-1][r]+sum(E[t]*D[j][r-t] for t in range(1, r+1))
    mu = [Q(1)]
    for r in range(1, q):
        known = sum((-1)**(j+1)*mu[j]*D[j][r-j] for j in range(1, r))
        mu.append((-1)**(r+1)*(E[r]-known))
    # Extract the Lagrange weights and independently solve orbit coordinates.
    roots = [0, 2, 3, 4, 6] if host == "B" else [0, Q(7, 2), 5, Q(13, 2), 9]
    weights = []
    for root in roots:
        poly = [Q(1)]
        for t in roots:
            if t != root:
                a = [Q(0)]*(len(poly)+1)
                for i, y in enumerate(poly):
                    a[i] -= t*y/(root-t)
                    a[i+1] += y/(root-t)
                poly = a
        weights.append(sum(a*b for a, b in zip(poly, mu)))
    assert all(w >= 0 for w in weights) and sum(weights) == 1
    assert all(sum(a*b**j for a, b in zip(weights, roots)) == mu[j] for j in range(q))
    row = {z: Q(z == ()) for z in parts}
    system = []
    for j in range(q):
        system.append([row[z] for z in parts]+[mu[j]])
        row = {z: (v*row[z]-sum(W[2][z][t]*row[t] for t in parts))/2 for z in parts}
    for j in range(q):
        r = next(i for i in range(j, q) if system[i][j])
        system[j], system[r] = system[r], system[j]
        system[j] = [x/system[j][j] for x in system[j]]
        for i in range(q):
            if i != j:
                system[i] = [x-system[i][j]*y for x, y in zip(system[i], system[j])]
    h = dict(zip(parts, (row[q] for row in system)))
    for w in parts:
        x = sum(delta(host, 4, w, z)*h[z] for z in parts)
        a = Q(2**len(w)*number(host, 4-sum(w)), n)
        assert x/a == counts[tuple(2*j for j in w)]


def charpoly(G, vertices):
    # Newton identities using powers of the signed adjacency matrix.
    V = list(vertices)
    n = len(V)
    S = [[G.get(tuple(sorted((i, j))), 0) for j in V] for i in V]
    C = [[int(i == j) for j in range(n)] for i in range(n)]
    tr, poly = [n], [1]
    for j in range(1, n+1):
        C = [[sum(row[a]*S[a][b] for a in range(n)) for b in range(n)] for row in C]
        tr.append(sum(C[z][z] for z in range(n)))
        x = -sum(poly[j-h]*tr[h] for h in range(1, j+1))
        assert x % j == 0
        poly.append(x//j)
    return poly


def sachs(rng):
    total = 0
    for n in range(3, 10):
        for j in range(4):
            G = {e: rng.choice((-1, 1)) for e in combinations(range(n), 2)
                 if not j or rng.randrange(3)}
            bare = {e: 1 for e in G}
            poly = charpoly(G, range(n))
            U, z = counts(G, n)
            w = [0]*(n+1)
            for (mask, part), num in U.items():
                v = [i for i in range(n) if not mask >> i & 1]
                for i, a in enumerate(charpoly(bare, v), mask.bit_count()):
                    w[i] += num*4**len(part)*a
            assert w == poly
            total += 1
    for k, n in ((2, 5), (3, 6), (4, 5), (4, 8), (5, 6)):
        G = {(i, j): rng.choice((-1, 1)) for i in range(k) for j in range(k, k+n)}
        _, z = counts(G, n+k)
        cp = charpoly(G, range(n+k))
        F = Counter()
        for part, count in z.items():
            F[sum(part)//2] += 4**len(part)*count
        for j in range(1, k+1):
            assert cp[2*j] == F[j]-(k-j+1)*(n-j+1)*F[j-1]
        assert not any(cp[i] for i in range(n+k+1) if i % 2 or i > 2*k)
        total += 1
    print("signed characteristic polynomials from all lengths", total, "OK")


def hamilton_graph(n, edges):
    # This routine uses the actual incidence matrices over F_2.
    edges = sorted(edges)
    M = [m for m in pairings("K", n//2) if set(m).issubset(edges)]
    J = [(i, j) for i, j in combinations(range(len(M)), 2)
         if shape(M[i], M[j]) == (n//2,)]
    assert J
    active = sorted(set(a for a, b in J) | set(b for a, b in J))
    graph = {i: set() for i in active}
    for a, b in J:
        graph[a].add(b)
        graph[b].add(a)
    comp, bip, col = 0, True, {}
    for a in active:
        if a in col:
            continue
        comp += 1
        col[a] = 0
        stack = [a]
        while stack:
            u = stack.pop()
            for v in graph[u]:
                if v not in col:
                    col[v] = 1-col[u]
                    stack.append(v)
                bip &= col[u] != col[v]
    x = [sum(1 << edges.index(e) for e in m) for m in M]
    masks = [x[i] ^ x[j] for i, j in J]
    assert len(set(masks)) == len(J)
    A = [{i: 1 for i in range(len(edges)) if v >> i & 1} for v in masks]
    rank = reduce_rows(A, 2)
    aug = reduce_rows([dict(list(row.items())+[(len(edges), 1)]) for row in A], 2)
    feasible = aug == rank
    assert not feasible or bip
    if len(edges) <= 15:
        pos = neg = 0
        for u in range(1 << len(edges)):
            h = sum((v & u).bit_count() % 2 for v in masks)
            pos += h == 0
            neg += h == len(J)
        assert pos == 1 << (len(edges)-rank)
        assert neg == feasible*pos
    return len(active), len(J), comp, bip, rank, feasible


def ham():
    def edge(x, y):
        return (min(x, y), max(x, y))
    a = [edge(3*i+j, 3*i+(j+1) % 3) for i in range(2) for j in range(3)]
    b = [(i, i+3) for i in range(3)]
    for title, n, edges in (("prism", 6, a+b), ("K6", 6, combinations(range(6), 2)),
                            ("K3,3", 6, product(range(3), range(3, 6))),
                            ("K4,4", 8, product(range(4), range(4, 8)))):
        z = hamilton_graph(n, edges)
        print(title, "active matchings, tours, components, bipartite, rank, all minus", z)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    rng = Random(1929)
    for host in ("K", "B"):
        for m in range(2, 7):
            data = orbit_data(host, m)
            if m == 4 or (host == "B" and m == 5):
                moment_test(host, m, data, rng)
    sachs(rng)
    ham()


if __name__ == "__main__":
    main()
