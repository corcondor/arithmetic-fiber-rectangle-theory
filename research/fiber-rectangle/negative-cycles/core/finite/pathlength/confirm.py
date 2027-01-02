"""Re-prove the elimination, using only the input order from patterns.py."""
from collections import Counter
from itertools import combinations, permutations

import patterns


def canonical(xs):
    a = []
    result = []
    for x in xs:
        if x not in a:
            a.append(x)
        result.append(a.index(x))
    return tuple(result)


def mix(p, q):
    for positions in combinations(range(len(p) + len(q)), len(p)):
        x, y = iter(p), iter(q)
        yield tuple(next(x if k in positions else y) for k in range(len(p) + len(q)))


def complete(order, n):
    # Count the restricted-growth words independently by Stirling numbers.
    t = [1] + [0] * n
    for _ in range(n):
        t = [0] + [t[j - 1] + j * t[j] for j in range(1, n + 1)]
    assert len(set(order)) == len(order) == sum(t)
    assert all(len(x) == n and x == canonical(x) for x in order)


def require_refinements(word, done):
    # A one-step split already has all its own refinements by induction.
    n = len(word)
    for x in set(word):
        positions = [j for j, v in enumerate(word) if v == x]
        for k in range(1, len(positions)):
            for c in combinations(positions[1:], k):
                assert canonical(-1 if j in c else word[j] for j in range(n)) in done


def blocks(a):
    # Overlapping intervals of occurrences give the inseparable components.
    R = sorted(x for x in set(a) if a.count(x) > 1)
    bounds = []
    right = -1
    for x in R:
        start, stop = a.index(x), len(a) - a[::-1].index(x) - 1
        if start > right:
            bounds.append(start)
        right = max(right, stop)
    return R, {x: sum(b <= a.index(x) for b in bounds) for x in R}


def labelings(a):
    R, blk = blocks(a)
    seeds = {0: [()], 1: [(0,)], 2: [(0, 1)], 3: [(0, 1, 2)],
             4: [(0, 1, 2, 3), (0, 1, 2, 4)]}
    offsets = {x: (blk[x] if x in R else 1 + len(R) + x) for x in set(a)}
    top = max(offsets.values()) + 1
    for seed in seeds[len(R)]:
        for perm in permutations(seed):
            values = dict(zip(R, perm))
            vec = {x: (values.get(x, 0),) + tuple(int(i == offsets[x]) for i in range(1, top))
                   for x in set(a)}
            assert len(set(vec.values())) == len(set(a))
            yield [vec[x] for x in a]


def serial(vec, known):
    n = len(vec)
    basis = tuple(range(n))
    diff = [vec[0]] + [tuple(x - y for x, y in zip(v, u))
                       for u, v in zip(vec, vec[1:])]

    def link(p):
        # Free multiplicative factor in increment zero. It appears at most once.
        r = [0] * len(vec[0])
        has_first = False
        path = []
        for i in p:
            has_first |= (i == 0)
            r = [s + t for s, t in zip(r, diff[i])]
            if not has_first:
                assert any(r)
            path.append((has_first, tuple(r)))
        return canonical(path) in known

    for i in reversed(range(1, n)):
        if not any(diff[i]):
            continue
        if all(v == basis or link(v) for v in mix((i,), basis[:i] + basis[i + 1:])):
            return True
    for i in reversed(range(1, n)):
        if vec[i - 1] in vec[i:]:
            continue
        if all(v == basis or link(v) for v in mix(basis[:i], basis[i:])):
            return True
    return False


def check(w, done):
    require_refinements(w, done)
    names, idx = blocks(w)
    if len(names) == len(set(idx.values())):
        return 'separate'
    for i in reversed(range(1, len(w))):
        if all(canonical(w[i:i + 1] + r) in done for r in mix(w[:i][::-1], w[i + 1:])):
            return 'integral'
    if all(serial(v, done) for v in labelings(w)):
        return 'series'
    positions = tuple(range(len(w)))
    for k in range(1, len(w) // 2 + 1):
        for part in combinations(positions, k):
            left = tuple(j for j in positions if j not in part)
            if all(p == positions or canonical(w[j] for j in p) in done for p in mix(left, part)):
                return 'binary'
    raise AssertionError(w)


if __name__ == '__main__':
    total = 0
    for d in range(1, 9):
        order = list(patterns.solve(d))
        complete(order, d)
        seen = set()
        counts = Counter()
        for w in order:
            counts[check(w, seen)] += 1
            seen.add(w)
        total += len(seen)
        print(d, len(seen), sorted(counts.items()))
    assert total == 5295
    print("All 5295 patterns checked by a second rule search.")
