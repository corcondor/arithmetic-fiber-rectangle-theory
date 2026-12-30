"""Affine families of Hamilton cycles for exact phase queries on complete graphs.

A Ladder with d controls names 2**d actual undirected Hamilton cycles.
tour(0) is an anchor. The sign changes along the d coordinates are read
in one ideal phase query by the Walsh transform. Nothing here assumes a
quantum device. The classical routine readout computes the same bits.
"""

from dataclasses import dataclass


def ring(t):
    """Unordered edges, including the return to the initial vertex."""
    return frozenset(tuple(sorted((x, y))) for x, y in zip(t, t[1:] + t[:1]))


@dataclass(frozen=True)
class Ladder:
    """Each column contains two vertices. An optional singleton moves between caps."""

    columns: tuple
    singleton: int | None = None

    @property
    def width(self):
        return len(self.columns) - 1 + int(self.singleton is not None)

    def tour(self, setting=0):
        if not 0 <= setting < 1 << self.width:
            raise ValueError("setting outside this family")
        upper, lower = [], []
        flip = 0
        for i, col in enumerate(self.columns):
            if i:
                flip ^= (setting >> (i - 1)) & 1
            upper.append(col[flip])
            lower.append(col[1 - flip])
        if self.singleton is not None:
            # The extra vertex lies between the last pair or between the first pair.
            if not (setting >> (self.width - 1)):
                upper.append(self.singleton)
            else:
                upper.insert(0, self.singleton)
        return tuple(upper + lower[::-1])

    def differences(self):
        """The d edge sets paired with the edge signs by the phase query."""
        pairs = self.columns
        checks = [
            frozenset(tuple(sorted((x, y))) for x in p for y in q) for p, q in zip(pairs, pairs[1:])
        ]
        if self.singleton is not None:
            checks.append(ring((*pairs[-1], self.singleton)) ^ ring((*pairs[0], self.singleton)))
        return tuple(checks)

    def readout(self, negative):
        """Classical evaluation for validation, given the negative edges."""
        f = {tuple(sorted(e)) for e in negative}
        return sum((len(f & row) % 2) << i for i, row in enumerate(self.differences()))


def alternate(length):
    """The graceful order 0,L-1,1,L-2,..., with all step lengths distinct."""
    return [i // 2 if i % 2 == 0 else length - 1 - i // 2 for i in range(length)]


def endpoint_one(length):
    """A graceful path ending at an index congruent to 1 modulo 3."""
    assert length >= 4 and length % 3 == 1
    w = alternate(length)
    if length % 2 == 0:
        return [length - 1 - x for x in w]
    # Reverse triples up to the last four positions. The final block
    # uses step lengths 1,2,3, joined to the preceding block by a 4.
    a = (length - 3) // 2
    seq = [w[i + j] for i in range(0, length - 4, 3) for j in (2, 1, 0)]
    return (seq + [a + 2, a + 1, a + 3, a])[::-1]


def odd_shift(m):
    """Choose the last cap so its equation kills the remaining solution."""
    assert m % 3
    half = m // 2
    zero = 2 if m % 3 == 1 else 1
    e = {i * half % m: int(i % 3 != zero) for i in range(m)}
    return next(s for s in range(m) if sum(e[(s + j) % m] for j in range(3)) % 2)


def complete_queries(n):
    """A minimum list of affine Walsh queries. See the proof for the access model."""
    if n < 3:
        raise ValueError("an order of at least three is required")
    if n <= 5:
        return tiny(n)
    odd = n % 2
    m = n - 1 - odd
    half = m // 2
    result = []
    for r in range(1, m):
        tip, spare = m, m + 1 if odd else None
        if odd and m % 3 == 0 and r == m - 1:
            tip, spare = spare, tip
        pairs = [(r, tip)] + [((r - j) % m, (r + j) % m) for j in range(1, half + 1)]
        result.append(Ladder(tuple(pairs), spare))

    shift = 0
    order = alternate(half)[::-1]
    if odd:
        if m % 3:
            shift = odd_shift(m)
        else:
            order = endpoint_one(half)
    pairs = [(shift, m)] + [((shift + 2 * j + 1) % m, (shift + 2 * j + 2) % m) for j in order]
    result.append(Ladder(tuple(pairs), m + 1 if odd else None))
    return result


def tiny(n):
    if n == 3:
        return []
    if n == 4:
        return [Ladder(((0, 1), (2, 3))), Ladder(((0, 2), (1, 3)))]
    return [
        Ladder(((0, 1), (2, 3)), 4),
        Ladder(((0, 1), (2, 4)), 3),
        Ladder(((0, 2), (1, 3)), 4),
        Ladder(((0, 2), (1, 4)), 3),
    ]
