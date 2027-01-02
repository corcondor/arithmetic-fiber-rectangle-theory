"""Eliminate endpoint classes. See open.md for the proof of each rule.
Yuta Shibahara (corcondor) x AI, January 2027. Python 3.10+, standard library.
"""
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import permutations


def patterns(n):
    """Restricted growth words. Output in lexicographic order."""
    if not n:
        yield ()
    else:
        for a in patterns(n - 1):
            for j in range(max(a, default=-1) + 2):
                yield a + (j,)


def canon(a):
    names = {}
    return tuple(names.setdefault(i, len(names)) for i in a)


def weave(a, b):
    if not a or not b:
        yield a + b
        return
    for z in weave(a[1:], b):
        yield a[:1] + z
    for z in weave(a, b[1:]):
        yield b[:1] + z


def separate(a):
    m = tuple(t for t in a if a.count(t) > 1)
    return len(set(m)) == sum(i == 0 or x != m[i - 1] for i, x in enumerate(m))


def refinements(a):
    def walk(i, p):
        if i == len(a):
            if p != a:
                yield p
            return
        for x in range(max(p, default=-1) + 2):
            if x not in p or a[p.index(x)] == a[i]:
                yield from walk(i + 1, p + (x,))
    return set(walk(0, ()))


def move(a, i, j):
    """Move increment i to slot j. The first increment carries a free factor."""
    t = a[i] - a[i - 1]
    if j < i:
        before = a[:j] if j else (-10**16,)
        return canon(before + tuple(v + t for v in a[max(0, j - 1):i]) + a[i + 1:])
    return canon(a[:i] + tuple(v - t for v in a[i + 1:j + 1]) + a[j:])


def covers(block):
    n = len(block)
    assert n <= 4
    if n < 3:
        yield tuple(10**i for i in range(n))
        return
    bases = ((0, 1, 2),) if n == 3 else ((0, 1, 2, 3), (0, 1, 2, 4))
    seen = set()
    for u in bases:
        for p in permutations(u):
            v = tuple(x + 20 * 10**k for x, k in zip(p, block))
            signature = canon(x - y for x in v for y in v)
            if signature not in seen:
                seen.add(signature)
                yield v


@lru_cache(None)
def vectors(block):
    return tuple(covers(block))


def representatives(a):
    repeats = sorted(k for k in set(a) if a.count(k) >= 2)
    group = {a[0]: 0}
    for j in range(1, len(a)):
        cut = not (set(a[:j]) & set(a[j:]))
        group[a[j]] = group[a[j - 1]] + int(cut)
    for vals in vectors(canon(group[k] for k in repeats)):
        dic = dict(zip(repeats, vals))
        yield tuple(dic.get(i, 10**(i + 6)) for i in a)


def series_cut(a, i):
    """Two monotone pointers. Equality at (p,q) is equality of pair sums."""
    n = len(a)
    assert 0 < i < n and a[i - 1] not in a[i:]

    def walk(p, q, v, mixed):
        if p == i and q == n:
            if mixed:
                yield canon(v)
            return
        if p < i:
            yield from walk(p + 1, q, v + (a[p] + a[q - 1],), mixed)
        if q < n:
            yield from walk(p, q + 1, v + (a[q] + (a[p - 1] if p else -10**17),),
                            mixed or p < i)
    yield from walk(0, i, (), False)


def direct(w, known):
    for j in range(len(w) - 1, 0, -1):
        if all(canon((w[j],) + b) in known for b in weave(w[:j][::-1], w[j + 1:])):
            return 'I' + str(j)
    if separate(w):
        return 'P'
    rules = []
    for a in representatives(w):
        n = len(a)
        rule = next(('S' + str(i) for i in range(1, n) if a[i] != a[i - 1] and
                     all(move(a, i, j) in known for j in range(n) if j != i)), None)
        if not rule:
            rule = next(('C' + str(i) for i in range(1, n) if a[i - 1] not in a[i:]
                         and all(v in known for v in series_cut(a, i))), None)
        if not rule:
            return None
        rules.append(rule)
    return '.'.join(rules)


def binary(w, known):
    order = tuple(range(len(w)))
    for mask in range(2, 1 << len(w), 2):
        left = tuple(i for i in order if not (mask >> i) & 1)
        right = tuple(i for i in order if (mask >> i) & 1)
        if all(y == order or canon(w[i] for i in y) in known for y in weave(left, right)):
            return 'B' + str(mask)


def solve(d):
    known = {}
    pending = {w: refinements(w) for w in sorted(patterns(d), key=lambda x: (-max(x), x))}
    while pending:
        for rule in (direct, binary):
            previous = len(known)
            for w in list(pending):
                if not pending[w] <= known.keys():
                    continue
                step = rule(w, known)
                if step:
                    known[w] = step
                    del pending[w]
            if len(known) != previous:
                break
        else:
            raise AssertionError((d, len(pending)))
    return known


def code(w):
    return ''.join(map(str, w))


def certificate(d):
    return ''.join(code(w) + ' ' + v + '\n' for w, v in solve(d).items())


if __name__ == '__main__':
    print('depth patterns    P    I    S    C    B   SHA-256 of ordered proof')
    for d, size in enumerate([1, 2, 5, 15, 52, 203, 877, 4140], 1):
        raw = certificate(d)
        lines = [line.split() for line in raw.splitlines()]
        assert len(lines) == size
        c = Counter('C' if 'C' in v else v[0] for w, v in lines)
        print('%5d %8d' % (d, size), ' '.join('%4d' % c[t] for t in 'PISCB'),
              sha256(raw.encode('ascii')).hexdigest())
        for w, tag in lines:
            if tag.startswith('B'):
                print('  two-subsequence shuffle:', w, 'second mask', tag[1:])
