"""Independent arithmetic checks for critical.tex. Standard library only.

Recover tour signs by solving a marked simple-eigenvalue problem on vertex
subsets. Compare its squared Walsh coefficients with actual ordered pairs.
The full finite graph rank calculation is in critical.cpp.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import factorial
from pathlib import Path

from burnside import count
from flux_hosts import minimal_hosts

if not __debug__:
    raise RuntimeError("Run without -O")

HERE = Path(__file__).resolve().parent


def burnside_check():
    transcript = iter((HERE / "critical.txt").read_text(encoding="utf8").splitlines())
    for n in range(4, 13, 2):
        cap = n // 2 - 1
        counts = minimal_hosts(n, cap)
        expected = ["n", n, "minimal", "by", "deficient", "size", *counts, "total", sum(counts)]
        assert next(transcript).split() == list(map(str, expected))
        scope, total = ("all", count(n, cap)) if n < 12 else ("minimal", sum(counts))
        assert next(transcript) == f"{scope} {total}"
        parts = []
        for family in ["half", "cut", "prism", "ordinary"]:
            name, value, *_ = next(transcript).split()
            assert name == family
            parts.append(int(value))
        assert sum(parts) == total
        print("Burnside", n, scope, total, "minimal by deficit", *counts)
    assert next(transcript) == "first ordinary extensions 2 ranks 26 29"
    assert next(transcript) == "all ranks verified"
    assert next(transcript, None) is None


def edges(k, kind, j=0):
    left, right = range(k), range(k, 2 * k)
    cross = {(x, y) for x in left for y in right}
    if kind == "pair":
        return sorted((cross - {(i, k + i) for i in range(j)}) | {(0, 1), (k, k + 1)})
    if kind == "half":
        return sorted(cross | set(list(combinations(right, 2))[:j]))
    if kind == "cut":
        return [
            (x, y)
            for x, y in combinations(range(2 * k), 2)
            if (x, y) != (0, 1) or j
            if not 2 <= x <= k < y
        ]
    if kind == "twins":
        return sorted(
            set(combinations(left, 2))
            | set(combinations(right, 2))
            | {(i, k + i) for i in left}
        )
    assert kind == "complete"
    return list(combinations(range(2 * k), 2))


def tours(n, graph):
    """Enumerate undirected tours with full edge coordinates."""
    adj = [dict() for _ in range(n)]
    for i, (x, y) in enumerate(graph):
        adj[x][y] = adj[y][x] = 1 << i

    def visit(u, first, used, mask):
        if used == (1 << n) - 1:
            if first < u and 0 in adj[u]:
                yield mask | adj[u][0]
            return
        for v, bit in adj[u].items():
            if not (used >> v & 1):
                yield from visit(v, first, used | (1 << v), mask | bit)

    for v, bit in adj[0].items():
        yield from visit(v, v, 1 | (1 << v), bit)


def eigen_coefficient(n, graph, f, subset):
    """[g^n] of the root-0 level. Normalize the eigenvector at vertex 0."""
    a = [[] for _ in range(n)]
    for i, (x, y) in enumerate(graph):
        if subset >> x & subset >> y & 1:
            sign = 1 - 2 * (f >> i & 1)
            a[x].append((y, sign))
            a[y].append((x, sign))
    vector = [[1] + [0] * (n - 1)]
    energy = [1]
    for r in range(1, n + 1):
        z = [sum(sign * vector[-1][v] for v, sign in row) for row in a]
        energy.append(z[0])
        if r == n:
            break
        z[0] = 0
        for i in range(1, n):
            z[i] -= sum(energy[t] * vector[r - t][i] for t in range(1, r))
        vector.append(z)
    return energy[n]


def walsh(values):
    a = values[:]
    step = 1
    while step < len(a):
        for start in range(0, len(a), 2 * step):
            for j in range(start, start + step):
                a[j], a[j + step] = a[j] + a[j + step], a[j] - a[j + step]
        step *= 2
    return a


def eliminate(words):
    pivots = {}
    for w in words:
        while w:
            i = w.bit_length() - 1
            if i not in pivots:
                pivots[i] = w
                break
            w ^= pivots[i]
    return pivots


def check_eigen(k, kind, j, expected):
    n = 2 * k
    graph = edges(k, kind, j)
    hamilton = list(tours(n, graph))
    # Tree gauge gives one representative per switching class. Chords
    # also determine all edge sets of even degree, including differences.
    comp = list(range(n))
    chords = []
    for i, (x, y) in enumerate(graph):
        if comp[x] == comp[y]:
            chords.append(i)
        else:
            comp = [comp[x] if c == comp[y] else c for c in comp]
    assert len(chords) == len(graph) - n + 1
    words = [sum((t >> i & 1) << j for j, i in enumerate(chords)) for t in hamilton]
    assert len(set(words)) == len(hamilton)
    squares = []
    pos = neg = 0
    for x in range(1 << len(chords)):
        f = sum((x >> j & 1) << i for j, i in enumerate(chords))
        squarefree = sum(
            (-1) ** (n - subset.bit_count()) * eigen_coefficient(n, graph, f, subset)
            for subset in range(1, 1 << n, 2)
        )
        signed = sum((-1) ** (x & t).bit_count() for t in words)
        assert squarefree == 2 * signed
        pos += signed == len(words)
        neg += signed == -len(words)
        squares.append(signed**2)
    spectrum = walsh(squares)
    pairs = Counter(a ^ b for a in words for b in words)
    assert all(v == len(squares) * pairs[i] for i, v in enumerate(spectrum))
    rank = len(eliminate(pairs))
    assert pos + neg == 1 << (len(chords) - rank)
    assert (pos, neg) == expected
    print(
        "eigen",
        n,
        kind,
        j,
        "classes",
        len(squares),
        "tours",
        len(words),
        "rank",
        rank,
        "all positive",
        pos,
        "all negative",
        neg,
    )


def exceptions(hamilton, m):
    """Orthogonal complement of actual differences, via back substitution."""
    pivots = eliminate(t ^ hamilton[0] for t in hamilton)
    words = [0]
    for i in range(m):
        if i not in pivots:
            words += [w | (1 << i) for w in words]
        else:
            words = [w | (((pivots[i] & w).bit_count() % 2) << i) for w in words]
    assert len(words) == 1 << (m - len(pivots))
    assert all((w & p).bit_count() % 2 == 0 for w in words for p in pivots.values())
    return words


def order_profile(words):
    profile = {}
    last = 0
    for r in sorted({w.bit_count() for w in words} - {0}):
        d = len(eliminate(w for w in words if w.bit_count() <= r))
        if d > last:
            profile[r] = d - last
            last = d
        if len(words) == (1 << last):
            break
    return profile


def verify_split(k, kind, j, target):
    graph = edges(k, kind, j)
    hamilton = list(tours(2 * k, graph))
    words = exceptions(hamilton, len(graph))
    profile = order_profile(words)
    assert profile == target, (k, kind, j, profile, target)
    print(
        "field",
        2 * k,
        kind,
        j,
        "tours",
        len(hamilton),
        "dimension increments",
        *[f"{d}:{v}" for d, v in profile.items()],
    )
    if kind != "pair":
        return
    # Find the lowest nonzero displacement from the actual signing space.
    (z,) = [w for w in words if w.bit_count() == 2]
    e, f = (1 << i for i in range(len(graph)) if z >> i & 1)
    assert (e | f) == (1 << graph.index((0, 1)) | 1 << graph.index((k, k + 1)))
    joint = Counter(t & z for t in hamilton)
    assert set(joint) == {0, z}
    h0, h1 = joint[0], joint[z]
    eta = Fraction(4 * h0 * h1, (h0 + h1) ** 2)

    def penalty(w):
        amplitude = sum((-1) ** (t & w).bit_count() for t in hamilton)
        return 1 - Fraction(amplitude, len(hamilton)) ** 2

    # Sum both orders of flips, including the character difference.
    second = 2 / penalty(e) + 2 / penalty(f)
    # Solve E^2 - eta E - 4g^2 = 0 at the simple zero root to order six.
    energy = [Fraction(0)]
    for r in range(1, 7):
        energy.append(
            (sum(energy[t] * energy[r - t] for t in range(1, r)) - 4 * (r == 2)) / eta
        )
    assert -energy[2] == second
    assert energy[4] == 16 / eta**3 and energy[6] == -128 / eta**5
    # Inclusion-exclusion on the deleted cross edges (Section 19).
    avoid = 1 - Fraction(2 * j, k)
    if j == 2:
        avoid += Fraction(2 * (2 * k - 3), k * (k - 1) ** 2)
    both = 1 - Fraction(j, 2 * (k - 1))
    assert h0 == factorial(k) * factorial(k - 1) * avoid / 2
    assert h1 == 2 * factorial(k - 1) * factorial(k - 2) * both
    if not j:
        length = k * (k - 1)
        assert second == Fraction((length + 4) ** 2, 4 * length)
    print("  avoid", h0, "use", h1, "penalty", eta, "gap coefficient", second)


def main():
    burnside_check()
    for case in [
        (2, "half", 0, (1, 1)),
        (2, "half", 1, (2, 2)),
        (2, "complete", 0, (2, 0)),
        (3, "half", 2, (4, 0)),
        (3, "cut", 0, (4, 4)),
        (3, "cut", 1, (8, 8)),
        (3, "twins", 0, (4, 0)),
        (3, "pair", 0, (2, 0)),
    ]:
        check_eigen(*case)
    for k in (3, 4, 5, 6):
        verify_split(k, "half", 1, {1: 1, k: 2 * k - 1})
    for j in (0, 1):
        verify_split(6, "cut", j, {**({1: 1} if j else {}), 5: 4, 6: 8, 8: 2})
    for k in (5, 6):
        for j in range(3):
            extra = 2 * k - 4 + 2 * j
            target = {2: 1, k: min(extra, 2 * k - 1)}
            if j < 2:
                target[k + 1] = 2 * k - 1 - extra
            verify_split(k, "pair", j, target)
    print("all independent checks passed")


if __name__ == "__main__":
    main()
