"""Test the tour lists, dual edge flips and exact operator identities.

The samples of larger hosts are regression checks. The proof of coverage
of all small hosts uses critical.cpp and independent orbit counts.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import factorial
from random import Random

from critical import edges, tours
from dirac_basis import certificate

if not __debug__:
    raise RuntimeError("Run without -O")


def ring_mask(c, labels, n):
    assert sorted(c) == list(range(n))
    mask = 0
    for i in range(n):
        u, v = sorted((c[i - 1], c[i]))
        mask |= 1 << labels[u, v]
    assert mask.bit_count() == n
    return mask


def check_list(k, graph, expected=None, target=None, exhaust=True):
    n = 2 * k
    cert = certificate(n, graph, exhaust=exhaust)
    assert set(cert.edges) == {tuple(sorted(e)) for e in graph}
    assert expected is None or cert.family == expected
    if target is None:
        target = len(cert.edges) - n
    assert len(cert.tests) == target + 1
    assert len(cert.decision) == target + int(cert.family == "cut")
    labels = {e: i for i, e in enumerate(cert.edges)}
    masks = [ring_mask(t, labels, n) for t in cert.tests]
    assert tuple(masks[0] ^ h for h in masks[1:]) == cert.differences
    dual = cert.dual()
    assert len(dual) == target
    for i, w in enumerate(dual):
        assert w.bit_length() <= len(labels)
        assert all(
            ((w & row).bit_count() & 1) == (i == j) for j, row in enumerate(cert.differences)
        )
    assert cert.witnesses([]) is None
    assert cert.witnesses(cert.edges) is None
    if dual:
        w = dual[-1]
        answers = cert.witnesses(e for i, e in enumerate(cert.edges) if w >> i & 1)
        assert [((ring_mask(t, labels, n) & w).bit_count() & 1) for t in answers] == [0, 1]
    return cert


def truth_tables():
    checked = 0
    for k, kind, j, target in [
        (2, "half", 0, 0),
        (2, "half", 1, 0),
        (2, "complete", 0, 2),
        (3, "cut", 0, 2),
        (3, "cut", 1, 2),
        (3, "twins", 0, 2),
        (3, "half", 2, 4),
        (3, "pair", 0, 5),
    ]:
        graph = edges(k, kind, j)
        cert = check_list(k, graph, target=target)
        actual = list(tours(2 * k, graph))
        labels = {e: i for i, e in enumerate(graph)}
        measured = [ring_mask(t, labels, 2 * k) for t in cert.decision]
        a = target
        signals = Counter()
        for x in range(1 << len(graph)):
            mixed = len({(t & x).bit_count() & 1 for t in actual}) > 1
            observed = [(t & x).bit_count() & 1 for t in measured]
            yes = len(set(observed)) > 1 if cert.family == "cut" else any(observed)
            pattern = tuple((w & x).bit_count() & 1 for w in cert.differences)
            signals[pattern] += 1
            assert yes == mixed == any(pattern)
            checked += 1
        assert len(signals) == 1 << a
        assert set(signals.values()) == {1 << (len(graph) - a)}
    print("signings checked by direct enumeration", checked)


def operators():
    # Compare the full edge-register operator applied by hand with
    # product eigenvectors on every translate of the dual-flip group.
    # At g=3/8 the two energies per check are -1/8 and 9/8.
    total = 0
    for k, kind in [(2, "complete"), (3, "twins"), (3, "cut")]:
        graph = edges(k, kind)
        cert = check_list(k, graph, target=2)
        z, w = cert.dual()
        rows = cert.differences
        for f in range(1 << len(graph)):
            if any((f & row).bit_count() % 2 for row in rows):
                continue
            for alpha, beta in [(1, 1), (1, -9), (-9, 1), (-9, -9)]:
                # Unnormalized single-check eigenvectors (3,1) and (3,-9).
                psi = {f: 9, f ^ z: 3 * alpha, f ^ w: 3 * beta, f ^ z ^ w: alpha * beta}
                eigen8 = -alpha - beta
                for x, amplitude in psi.items():
                    h0 = sum((x & row).bit_count() % 2 for row in rows)
                    assert (
                        8 * h0 * amplitude - 3 * (psi[x ^ z] + psi[x ^ w]) == eigen8 * amplitude
                    )
                total += 1
    print("exact eigenvectors at field 3/8", total)


def split_graph(k, s, size):
    # s independent separator vertices, two complete components.
    return [
        (x, y)
        for x, y in combinations(range(2 * k), 2)
        if not (s <= x < s + size <= y) and not y < s
    ]


def example(k, mode):
    if mode in ("cut", "half", "near"):
        if mode == "cut":
            return edges(k, "cut", 0)
        return [
            (u, v) for u, v in combinations(range(2 * k), 2) if v >= k - int(mode == "near")
        ]
    if mode == "unequal":
        return split_graph(k, 3, k - 2)
    if mode == "equal":
        return split_graph(k, 4, k - 2)
    return edges(k, mode)


def smaller(rng, k, graph, chance):
    deg = Counter(v for e in graph for v in e)
    rng.shuffle(graph)
    result = []
    for x, y in graph:
        if min(deg[x], deg[y]) > k and (chance == 1 or rng.random() < chance):
            deg[x] -= 1
            deg[y] -= 1
        else:
            result.append((x, y))
    return result


def structural():
    sample = 0
    for k in (7, 8, 9):
        for mode in ["half", "cut", "unequal", "equal", "near", "complete", "twins", "pair"]:
            case = {"complete": "high", "twins": "high", "pair": "near"}.get(mode, mode)
            target = {"half": (k - 1) ** 2, "cut": k * k - k - 4}.get(mode)
            check_list(k, example(k, mode), case, target)
            sample += 1
        check_list(k, split_graph(k, 4, k - 3), "unequal")
        sample += 1
    rng = Random(3112)
    for k in (7, 8, 9):
        for _ in range(16):
            check_list(k, smaller(rng, k, example(k, "complete"), 1))
            sample += 1
    rng = Random(30861)

    def permuted(k, graph):
        labels = list(range(2 * k))
        rng.shuffle(labels)
        check_list(k, [(labels[x], labels[y]) for x, y in graph])

    for k in (7, 8, 9):
        for s, sz in ((3, k - 2), (4, k - 3), (4, k - 2)):
            for _ in range(9):
                graph = split_graph(k, s, sz) + list(combinations(range(s), 2))
                permuted(k, smaller(rng, k, graph, 0.84))
                sample += 1
        for j in (1, 2, 3, 4):
            graph = [
                (x, y)
                for x, y in example(k, "near")
                if not (x < k - 1 and y == k - 1 and x >= j)
            ]
            permuted(k, graph)
            sample += 1
        for _ in range(8):
            permuted(k, smaller(rng, k, example(k, "near"), 1))
            sample += 1
    print("order 14, 16 and 18 structural samples", sample)


def examples():
    for k, mode, total in [
        (5, "pair", 1728),
        (7, "cut", factorial(6) ** 2),
        (7, "half", factorial(7) * factorial(6) // 2),
        (10, "complete", factorial(19) // 2),
    ]:
        target = {"half": (k - 1) ** 2, "cut": k * k - k - 4}.get(mode)
        graph = example(k, mode)
        if k == 5:
            assert len(list(tours(2 * k, graph))) == total
        cert = check_list(k, graph, target=target, exhaust=False)
        a = len(cert.differences)
        print(
            2 * k,
            mode,
            "tours",
            total,
            "comparison",
            len(cert.tests),
            "decision",
            len(cert.decision),
            "gap",
            Fraction(4 * a, (a + 1) ** 2),
        )


if __name__ == "__main__":
    truth_tables()
    operators()
    structural()
    examples()
    print("all basis checks passed")
