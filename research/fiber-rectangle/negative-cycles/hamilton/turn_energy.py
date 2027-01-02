"""Tour averages under coherent sign changes. All energy calculations
use fractions. No numerical differentiation or matrix eigensolver.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import comb, factorial
from pathlib import Path

from path_lifts import bvector, example, fibers, turns
from tour_groups import tours
from odd_turns import make


def words(columns):
    seen = {0}
    for y in columns:
        if y not in seen:
            seen |= {x ^ y for x in seen}
    return seen


def orderwise(H, cols):
    # List relations R by their number of tours and by the indicators
    # on which their parity is odd. This is independent of the energy.
    h = len(H)
    track = Counter()
    for k in range(0, h+1, 2):
        for I in combinations(range(h), k):
            y = 0
            for j in I:
                y ^= H[j]
            if not y:
                mask = sum(1 << j for j in I)
                tag = sum(((col & mask).bit_count() % 2) << i for i, col in enumerate(cols))
                track[k, tag] += 1
    return track


@lru_cache(None)
def energy(h, s):
    # Solve E^2-E+lambda*M-lambda^2=0 coefficient by coefficient.
    a = [F(0), F(s, h)]
    for i in range(2, h+1):
        a.append(sum(a[j]*a[i-j] for j in range(1, i))-(i == 2))
    return a


def hist(X, h):
    return Counter(h-2*x.bit_count() for x in X)


def coefficient(HH, h, i):
    return sum(number*energy(h, s)[i] for s, number in HH.items())/sum(HH.values())


def catalan(n):
    return comb(2*n, n)//(n+1)


def recover(delta, h):
    # Invert the triangular polynomial expressing each even energy
    # coefficient in terms of the moments. Then count parity supports.
    moments = {0: F(0)}
    counts = {}
    for t in range(2, h+1, 2):
        z = delta[t]
        for j in range(t//2, t):
            z -= (-1)**(t-j)*catalan(j-1)*comb(j, t-j)*moments[2*j-t]
        moments[t] = z/catalan(t-1)
        w = (h**t)*moments[t]
        for a, c in counts.items():
            w -= c*tuples(h, a, t)
        counts[t] = w/factorial(t)
    assert all(c.denominator == 1 for c in counts.values())
    return {a: int(c) for a, c in counts.items() if c}


@lru_cache(None)
def tuples(h, a, t):
    # Ordered t-tuples with a prescribed parity support of size a.
    if a < 0 or a > h or a > t:
        return 0
    if t == 0:
        return int(a == 0)
    return a*tuples(h, a-1, t-1)+(h-a)*tuples(h, a+1, t-1)


def verify(E, v, H, check_polarities=False, check_lift=False):
    h = len(H)
    X = [bvector(z) for z in zip(*H)]+[(1 << h)-1]
    Q = [bvector(z) for z in turns(E, H, v)[3]]
    track = orderwise([bvector(x) for x in H], Q)
    missing = Counter()
    for (a, b), num in track.items():
        if b:
            missing[a] += num
    raw = words(X)
    aug = words(X+Q)
    assert len(raw)*sum(track.values()) == 2**h
    assert len(aug)*sum(c for (a, b), c in track.items() if not b) == 2**h
    assert len(aug) == len(raw)*len(set(z for a, z in track))
    A, B = hist(raw, h), hist(aug, h)
    delta = {i: coefficient(A, h, i)-coefficient(B, h, i) for i in range(h+1)}
    assert all(not delta[i] for i in range(1, h+1, 2))
    assert recover(delta, h) == missing
    if not missing:
        assert raw == aug and all(not x for x in delta.values())
        return 0, F(0), 0
    d = min(missing)
    assert d >= 6 and all(delta[i] == 0 for i in range(d))
    assert delta[d] == F(catalan(d-1)*factorial(d)*missing[d], h**d)
    if check_polarities:
        # At every even order, invert the transform in the control bits.
        # Individual parity labels must then give their own counts.
        states = []
        for b in range(1 << len(Q)):
            tag = 0
            for i, q in enumerate(Q):
                if b >> i & 1:
                    tag ^= q
            states.append(hist([x ^ tag for x in raw], h))
        for z in range(1, 1 << len(Q)):
            signs = [(-1)**((b & z).bit_count()) for b in range(len(states))]
            transform = {i: sum(w*coefficient(X, h, i) for w, X in zip(signs, states))/len(states)
                         for i in range(2, h+1, 2)}
            assert recover(transform, h) == {a: c for (a, b), c in track.items() if b == z}
    if check_lift:
        # Independently enumerate all possible sign responses of the
        # full lift and retain exactly the fiber-constant ones.
        EE, HH = fibers(E, (v,), H)
        cols = [bvector(z) for z in zip(*HH)]+[(1 << len(HH))-1]
        full = words(cols)
        indices = {z: j for j, z in enumerate(HH)}
        rows = [[indices[z] for z in fibers(E, (v,), [t])[1]] for t in H]
        keep = {sum(((x >> a) & 1) << j for j, (a, b) in enumerate(rows))
                for x in full if all(not ((x >> a ^ x >> b) & 1) for a, b in rows)}
        assert keep == aug
    return d, delta[d], missing[d]


def run():
    lines = Path(__file__).with_name("marked_paths.txt").read_text(encoding="utf-8").splitlines()
    freq = Counter()
    for row in lines:
        a = row.split()
        if len(a) != 14 or not a[0].isdigit() or a[3] != "1":
            continue
        E = example(int(a[1]), int(a[2]))
        H = tours(E)
        r = verify(E, 10, H, True, True)
        assert r == (6, F(30240, len(H)**6), 1)
        freq[len(H), str(r[1])] += 1
    assert sum(freq.values()) == 27
    print("All minimal positive cases: (tours, energy difference at order six), count", sorted(freq.items()))
    E = example(906537549856, 252)
    assert verify(E, 10, tours(E)) == (0, 0, 0)
    print("Two odd components without global correction: no difference.")
    for g, r in [(3, 2), (3, 3), (3, 4), (3, 5), (5, 2), (5, 3), (7, 2), (9, 2)]:
        E, v, H = make(g, r)
        d, coeff, num = verify(E, v, H, r*g <= 15)
        assert d == 2*g and num == comb(r, 2)
        print("g", g, "r", r, "first", d, "supports", num, "coefficient", str(coeff))
    print("Exact response spaces, parity supports, energy coefficients and inverse formulas agree.")


if __name__ == "__main__":
    run()
