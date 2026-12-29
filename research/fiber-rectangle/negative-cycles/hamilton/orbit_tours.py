"""Uniform orbits of signings on a fixed Hamiltonian host.
Python 3.10+ standard library. Run python -B orbit_tours.py.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import factorial, gcd


def bits(x):
    while x:
        t = x & -x
        yield t.bit_length()-1
        x ^= t


def transform(x, table):
    w = 0
    for j in bits(x):
        w ^= table[j]
    return w


def basis(rows):
    out = {}
    for x in rows:
        while x:
            t = x & -x
            if t not in out:
                out[t] = x
                break
            x ^= out[t]
    return tuple(sorted(out.values(), key=lambda v: v & -v))


def reduce_mod(x, B):
    for y in B:
        if x & (y & -y):
            x ^= y
    return x


def rank(L):
    return len(basis(L))


def edge(u, v):
    return (min(u, v), max(u, v))


def circle(n):
    return [edge(i, (i+1) % n) for i in range(n)]


def rotated(P):
    for Q in (P, P[::-1]):
        for j in range(len(Q)):
            yield Q[j:]+Q[:j]


def tours(n, E):
    adj = [[] for _ in range(n)]
    for i, (u, v) in enumerate(E):
        adj[u].append((v, 1 << i))
        adj[v].append((u, 1 << i))

    def paths(P, x):
        for v, y in adj[P[-1]]:
            if v == 0 and len(P) == n and P[1] < P[-1]:
                yield P, x | y
            if v not in P:
                yield from paths(P+(v,), x | y)
    return list(paths((0,), 0))


def hosts(n):
    # Fix the numbered tour. Relabel along every tour and mark the
    # corresponding chord masks as one isomorphism class.
    C = circle(n)
    chords = sorted(set(combinations(range(n), 2))-set(C))
    seen = set()
    for mask in range(1 << len(chords)):
        if mask in seen:
            continue
        E = C+[chords[i] for i in bits(mask)]
        ix = {e: 1 << i for i, e in enumerate(E)}
        T = tours(n, E)
        aut = []
        orbit = set()
        for P, _ in T:
            for g in rotated(P):
                m = sum(1 << j for j, (u, v) in enumerate(chords)
                        if edge(g[u], g[v]) in ix)
                orbit.add(m)
                if m == mask:
                    aut.append((g, tuple(ix[edge(g[u], g[v])] for u, v in E)))
        assert not seen.intersection(orbit)
        assert len(orbit)*len(aut) == 2*n*len(T)
        seen.update(orbit)
        yield E, T, aut
    assert len(seen) == 1 << len(chords)


def cycle_basis(n, E):
    # Cycle formed by each non-tree edge and the numbered path.
    return [(1 << n)-1]+[(1 << j) | ((1 << y)-(1 << x))
                         for j, (x, y) in enumerate(E) if j >= n]


def counts(n, E, H, aut, switching):
    Z = cycle_basis(n, E) if switching else [1 << j for j in range(len(E))]
    W = basis(t ^ H[0] for t in H)
    h = len(H)
    sums = [0]*3
    for g, table in aut:
        U = basis(t ^ transform(t, table) for t in Z)
        # Number of fixed sign classes, fixed common-sign classes
        # and the sum of squared sign imbalances over fixed classes.
        x = 1 << (len(Z)-len(U))
        y = 1 << (len(Z)-rank(U+W))
        pair = sum(k*k for k in Counter(reduce_mod(t, U) for t in H).values())
        assert h <= pair <= h*min(1 << len(U), h)
        sums[0] += x
        sums[1] += y
        sums[2] += x*pair
        if all(g[j] == (g[0]+j) % n for j in range(n)):
            order = n//gcd(n, g[0])
            assert order*len(U) >= (order-2)*(len(E)-n)
    assert all(x % len(aut) == 0 for x in sums)
    a, b, d = (x//len(aut) for x in sums)
    assert F(1, 1 << len(W)) <= F(b, a) <= F(d, a*h*h) <= 1
    assert d >= a*h
    return a, b, d


def direct(n, E, H, aut, switching):
    # Generate orbits directly. For switching use the unique representative
    # positive on the path 0--1--...--(n-1).
    start = n-1 if switching else 0
    states = 1 << (len(E)-start)
    seen = bytearray(states)
    if switching:
        norm = []
        for v in range(1 << start):
            y = v
            for i in bits(v):
                y ^= sum(1 << j for j, (s, t) in enumerate(E) if s <= i < t)
            assert not y & ((1 << start)-1)
            norm.append(y)
    else:
        norm = [0]
    a = b = d = 0
    for label in range(states):
        if seen[label]:
            continue
        z = label << start
        # z plus the corresponding cut cancels its tree coordinates.
        for _, t in aut:
            y = transform(z, t)
            y = ((y >> start) ^ (norm[y & ((1 << start)-1)] >> start))
            seen[y] = 1
        S = sum(1-2*((z & w).bit_count() & 1) for w in H)
        a += 1
        b += abs(S) == len(H)
        d += S*S
    assert all(seen)
    return a, b, d


def check_family(n, E, H):
    # Constrain a star whenever its projected affine space permits
    # a non-degree-two vector. Check the multiplicative loss at each step.
    stars = [sum(1 << j for j, e in enumerate(E) if v in e) for v in range(n)]
    k = len(E)-n
    assert len(H)**5 <= 18*24**k
    family = set(H)
    start = rank(t ^ H[0] for t in H)
    consumed = paid = 0
    while True:
        for star in stars:
            fibres = defaultdict(set)
            for t in family:
                fibres[t & star].add(t)
            base = next(iter(fibres))
            B = basis(v ^ base for v in fibres)
            s = len(B)
            permitted = {base ^ transform(i, B) for i in range(1 << s)}
            if all(v.bit_count() == 2 for v in permitted):
                continue
            assert s and len(fibres)**3 <= 6**s
            assert len(fibres)**10 * 4**(3*s+1) <= 2**(10*s) * 3**(3*s+1)
            assert star.bit_count() >= s+1
            consumed += star.bit_count()-2
            paid += s
            family = max(fibres.values(), key=len)
            break
        else:
            break
    C = min(family)
    V = basis(t ^ C for t in family)
    d = len(V)
    assert 4*d + consumed <= 2*k and d+paid <= start
    assert len(H)**3 <= len(family)**3*6**(start-d)
    U = [C ^ transform(i, V) for i in range(1 << d)]
    assert all(all((u & s).bit_count() == 2 for s in stars) for u in U)
    # Incident singletons and pairs annihilating V are tested on the
    # cycle space. Count only pairs at vertices of degree at most 18.
    Z = cycle_basis(n, E)
    fields = set()
    for s in stars:
        if s.bit_count() == 2:
            continue
        fields.update(1 << i for i in bits(s))
        if s.bit_count() <= 18:
            fields.update((1 << i) | (1 << j) for i, j in combinations(bits(s), 2))
    checks = [x for x in fields if all((x & v).bit_count() % 2 == 0 for v in V)]
    q = rank(sum(((x & z).bit_count() & 1) << i for i, z in enumerate(Z))
             for x in checks)
    if k:
        assert 4*q >= k
    # Every traversed interior star is read from the already chosen edges.
    for P, w in tours(n, E):
        if w != C:
            continue
        ix = {e: 1 << j for j, e in enumerate(E)}
        edgeword = [ix[edge(P[i], P[(i+1) % n])] for i in range(n)]
        path = interior = 0
        for i, e in enumerate(edgeword):
            path |= e
            if i:
                interior |= stars[P[i]]
            assert rank(v & (path | interior) for v in V) == rank(v & path for v in V)
        assert rank(v & path for v in V) == d


def run():
    for n in range(3, 8):
        total = hosts_labeled = total_tours = 0
        ag = [0, 0]
        mono = [0, 0]
        checked = [0, 0]
        for E, T, aut in hosts(n):
            H = [x for _, x in T]
            h = len(H)
            hosts_labeled += factorial(n)//len(aut)
            total += 1
            total_tours += h
            check_family(n, E, H)
            for j in (0, 1):
                a, b, d = counts(n, E, H, aut, j)
                if n <= 6:
                    assert direct(n, E, H, aut, j) == (a, b, d)
                    checked[j] += 1
                ag[j] += a
                mono[j] += b
                family = None
                if n == 4 and len(E) == 6:
                    family = "K4"
                elif n == 6 and len(E) == 9 and h in (3, 6) and len(aut) in (12, 72):
                    family = "prism" if h == 3 else "K33"
                elif n == 7 and h == 6 and len(aut) == 12 and len(E) == 12 and any(
                        sum(v in e for e in E) == 6 for v in range(n)):
                    family = "wheel"
                if family:
                    print(family, "h", h, "a", rank(t ^ H[0] for t in H), "switching", j,
                          "orbits", a, "common", b, "mean square", str(F(d, a*h*h)))
        assert (total, total_tours) == {3: (1, 1), 4: (3, 5), 5: (8, 29),
                                       6: (48, 308), 7: (383, 4966)}[n]
        print("n", n, "hosts", total, "labeled", hosts_labeled, "tours", total_tours,
              "orbit totals", ag, "common", mono, "direct", checked)
    print("Orbit averages, ranks and carrier checks agree.")


if __name__ == "__main__":
    run()
