"""Hamilton tour lattices. Standard library, Python 3.10+. No random input.
Use python -B tour_groups.py. The very small quantum checks are separate.
"""
from collections import Counter
from itertools import combinations
from math import gcd


def pair(a, b):
    assert a != b
    return (a, b) if a < b else (b, a)


def family(q):
    """The spine is A-u0-v1-u1-...-u(k-1)-B. V labels are 0..k."""
    assert q >= 2
    k = q + 1
    E = [pair(k+1+i, j) for i in range(k) for j in (i, i+1)]
    E += [pair(k+1+i, k if i == 0 or (0 < i < k-1 and i % 2) else 0)
          for i in range(k)]
    E += [pair(i, i+1) for i in range(k-1)]
    E += [pair(k-1, k if k % 2 == 0 else 0)]
    assert len(set(E)) == len(E) == 4*k
    return E


def adjacent(E):
    n = max(max(e) for e in E) + 1
    d = [set() for _ in range(n)]
    for a, b in E:
        d[a].add(b)
        d[b].add(a)
    return d


def three(E):
    d = adjacent(E)
    for gone in combinations(range(len(d)), 2):
        V = set(range(len(d))) - set(gone)
        stack = [V.pop()]
        while stack:
            y = stack.pop()
            for v in d[y] & V:
                V.remove(v)
                stack.append(v)
        if V:
            return False
    return True


def tours(E):
    """All unoriented tours by vertex DFS, without using the claimed list."""
    d = adjacent(E)
    n = len(d)
    start = min(range(n), key=lambda a: len(d[a]))
    ix = {e: i for i, e in enumerate(E)}
    hh = []

    def visit(u, w, left, mask):
        if not left:
            if u > w and start in d[u]:
                mask |= 1 << ix[pair(start, u)]
                hh.append(tuple(mask >> j & 1 for j in range(len(E))))
            return
        for v in d[u] & left:
            if len(left) > 1 and not d[v] & left:
                continue
            visit(v, w, left - {v}, mask | (1 << ix[pair(u, v)]))

    for w in d[start]:
        visit(w, w, set(range(n)) - {start, w}, 1 << ix[pair(start, w)])
    assert len(set(hh)) == len(hh)
    return sorted(hh)


def differences(rows):
    return [[a-b for a, b in zip(row, rows[0])] for row in rows[1:]]


def smith(rows):
    """Unimodular operations, then enforce divisibility on diagonal entries."""
    a = [list(r) for r in rows]
    out = []
    while a and a[0]:
        m, n = len(a), len(a[0])
        item = min(((abs(v), i, j) for i, r in enumerate(a)
                    for j, v in enumerate(r) if v), default=None)
        if item is None:
            break
        _, i, j = item
        a[0], a[i] = a[i], a[0]
        for row in a:
            row[0], row[j] = row[j], row[0]
        while True:
            for i in range(1, m):
                if a[i][0]:
                    q = a[i][0] // a[0][0]
                    a[i] = [x-q*y for x, y in zip(a[i], a[0])]
                    if a[i][0]:
                        a[0], a[i] = a[i], a[0]
                        break
            else:
                for j in range(1, n):
                    if a[0][j]:
                        q = a[0][j] // a[0][0]
                        for row in a:
                            row[j] -= q * row[0]
                        if a[0][j]:
                            for row in a:
                                row[0], row[j] = row[j], row[0]
                            break
                else:
                    break
        out.append(abs(a[0][0]))
        a = [row[1:] for row in a[1:]]
    for i in range(len(out)):
        for j in range(i+1, len(out)):
            a0, b0 = out[i], out[j]
            g = gcd(a0, b0)
            out[i], out[j] = g, (a0 // g)*b0
    return out


def masks(q):
    """List the predicted pair of spur masks for each internal edge."""
    k = q+1
    y, z = 1, 1 << (k-1)
    F = [y]
    for i in range(k-1):
        m = (1 << i if i > 0 else 0) + (1 << (i+1) if i+1 < k-1 else 0)
        if i % 2 == 0:
            m += y + z
        elif i == k-2:
            m += z
        F.append(m)
    pairs = list(zip(F, F[1:]))
    if k % 2:
        pairs.append((1 << (k-2), y+z))
    else:
        pairs.append((F[-1], z))
    return pairs


def ordered(q, H):
    k = q+1
    pos = {}
    for t in H:
        assert sum(t[3*k:]) == 1
        index = t[3*k:].index(1)
        spur = sum(x << j for j, x in enumerate(t[2*k:3*k]))
        assert (index, spur) not in pos
        pos[index, spur] = t
    assert len(pos) == 2*k
    return [pos[i, s] for i, duo in enumerate(masks(q)) for s in duo]


def witness(q):
    k = q+1
    d = (k-1)//2
    if k % 2:
        y, z = 1-d, d
    else:
        y, z = d+1, -d
    x = [y] + [i//2 if i % 2 == 0 else -z-i//2 for i in range(1, k-1)] + [z]
    return [0]*(2*k) + x + [-y]*(k-1) + [-1 if k % 2 else -z]


def inspect(q):
    k = q+1
    E = family(q)
    H = ordered(q, tours(E))
    assert three(E)
    assert all(0 < sum(c) < len(H) for c in zip(*H))
    diag = smith(differences(H))
    assert diag == [1]*(2*k-2) + [q]
    assert smith(H) == [1]*(2*k-1) + [q]
    for v, neighbors in enumerate(adjacent(E)):
        pairs = [[t[E.index(pair(v, a))] for a in sorted(neighbors)] for t in H]
        assert smith(differences(pairs)) == [1]*(len(neighbors)-1)
    w = witness(q)
    assert all(sum(a*b for a, b in zip(t, w)) % q == 0 for t in H)
    rel = [(-1)**(j//2+j%2) for j in range(2*k)]
    R = [sum(x*s for x, s in zip(col, rel)) for col in zip(*H)]
    assert all(r % q == 0 for r in R)
    assert R[2*k:3*k] == [-q] + [0]*(k-2) + [-q]
    print(q, 2*k+1, 4*k, len(H), len(diag), sum(d % 2 for d in diag), diag[-1])


def splice(E, F):
    d, e = adjacent(E), adjacent(F)
    a, b = [next(i for i, A in enumerate(rows) if len(A) == 3) for rows in (d, e)]
    mask = {i: j for j, i in enumerate(v for v in range(len(d)) if v != a)}
    off = len(mask)
    mask2 = {i: off+j for j, i in enumerate(v for v in range(len(e)) if v != b)}
    return ([pair(mask[x], mask[y]) for x, y in E if a not in (x, y)]
            + [pair(mask2[x], mask2[y]) for x, y in F if b not in (x, y)]
            + [pair(mask[x], mask2[y]) for x, y in zip(sorted(d[a]), sorted(e[b]))])


def splices():
    for raw, expected in [((2, 2), [2, 2]), ((2, 3), [6]), ((3, 3), [3, 3]),
                          ((2, 4), [2, 4]), ((2, 2, 3), [2, 6])]:
        E = family(raw[0])
        for t in raw[1:]:
            E = splice(E, family(t))
        H = tours(E)
        assert three(E)
        assert all(0 < sum(c) < len(H) for c in zip(*H))
        D = smith(differences(H))
        assert len(D) == len(E)-len(adjacent(E))-(len(raw)-1)
        assert [d for d in D if d > 1] == expected
        print("splice", raw, "n", len(adjacent(E)), "tours", len(H),
              "rank", len(D), "nonunit", expected)


def symbols(q, r):
    """Build the image over cyclic edge labels by admitting one edge at a time."""
    H = ordered(q, tours(family(q)))
    avail = {0}
    for col in zip(*H):
        prev = set(avail)
        code = [r**i for i, bit in enumerate(col) if bit]
        for t in prev:
            for j in range(1, r):
                t += sum((1-r if (t//s) % r == r-1 else 1)*s for s in code)
                avail.add(t)
    g = gcd(r, q)
    assert len(avail) == r**len(H)//g
    if g > 1:
        assert all(sum((-1)**(i//2+i%2)*(t//r**i % r) for i in range(len(H))) % g == 0
                   for t in avail)
    sub = Counter(t//r for t in avail)
    assert len(sub) == r**(len(H)-1) and set(sub.values()) == {r//g}
    assert sum(sum(j*r**i for i in range(len(H))) in avail for j in range(r)) == r
    print("q", q, "r", r, "outputs", len(avail), "first-symbol choices", r//g)


if __name__ == "__main__":
    print("q n m h affine-rank-Q affine-rank-F2 index")
    for q in range(2, 14):
        inspect(q)
    print("All stars have their full integral difference lattice.")
    splices()
    for q, r in ((2, 2), (2, 3), (2, 4), (2, 6), (3, 2), (3, 3),
                 (4, 2), (4, 3), (5, 2), (6, 2)):
        symbols(q, r)
    print("All checks passed.")
