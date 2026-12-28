"""Direct ternary census through order six, using signs of all simple cycles.

No switching reduction, tour rooting, or binary rank computation. Python 3.10+.
Read exceptions.txt only after making the independent counts.
"""
from collections import Counter
from itertools import combinations, permutations
from pathlib import Path


def census(n):
    vertices = list(range(n))
    edges = list(combinations(vertices, 2))
    idx = {ab: 1 << j for j, ab in enumerate(edges)}
    m = len(edges)
    incident = [0]*n
    through = [0]*n
    contains = [0]*m
    odd = ham = all_cycles = 0
    for j, (a, b) in enumerate(edges):
        incident[a] |= 1 << j
        incident[b] |= 1 << j

    for k in range(3, n+1):
        for w in combinations(vertices, k):
            for p in permutations(w[1:]):
                if p[0] > p[-1]:
                    continue
                c = (w[0],) + p
                bit = all_cycles+1
                all_cycles |= bit
                if k & 1:
                    odd |= bit
                if k == n:
                    ham |= bit
                for i in w:
                    through[i] |= bit
                for x, y in zip(c, c[1:]+c[:1]):
                    j = idx[min(x,y), max(x,y)].bit_length()-1
                    contains[j] |= bit

    # For every edge subset, store the cycles it destroys and the cycles it negates.
    hit = [0]
    signs = [0]
    for s in contains:
        hit += [x | s for x in hit]
        signs += [x ^ s for x in signs]
    full = (1 << m)-1
    counts = [0]*11
    rings = Counter()
    for g in range(1 << m):
        present = all_cycles ^ hit[full ^ g]
        tours = present & ham
        if not tours:
            continue
        counts[0] += 1
        counts[1] += 1 << g.bit_count()
        tests = []
        if n >= 4:
            for v in vertices:
                s = incident[v] & g
                if s.bit_count() == 2:
                    a, b = [u for u in vertices if u != v and incident[u] & s]
                    core = g & ~s & ~idx[min(a,b),max(a,b)]
                    left = all_cycles ^ hit[full ^ core]
                    tests.append((left, left & odd))
        parity = present & odd
        outside_v = [present & ~s for s in through]
        x = g
        while True:
            neg = signs[x] & present
            pos = not (neg & tours)
            mono = pos or (neg & tours) == tours
            ring = bool(neg) and sum(not (neg & s) for s in outside_v) >= 2
            if ring:
                rings["positive" if pos else "negative" if mono else "mixed"] += 1
            if mono:
                counts[2] += 1
            if mono and neg and neg != parity:
                small = any((neg & left) in (0, target) for left, target in tests)
                counts[3] += 1
                counts[4] += small
                counts[5] += not ring
                counts[6] += small and not ring
                counts[7] += pos
                counts[8] += pos and not ring
                counts[9] += bool(tests)
                counts[10] += not tests
            if x == 0:
                break
            x = (x-1) & g
    assert 0 < counts[1] <= 3**m
    return [n]+counts, [rings[s] for s in ("positive", "negative", "mixed")]


def examples():
    for n, core, spokes, expected in [
        (4, {(0,1):1, (1,2):1, (2,3):1, (0,3):1, (0,2):-1}, {}, (1,0)),
        (4, {e:(-1 if e==(0,2) else 1) for e in combinations(range(4), 2)}, {}, (1,2)),
        (5, {e:(-1 if e==(0,1) else 1) for e in combinations(range(4), 2)},
         {(0,4):1,(1,4):1}, (2,0)),
        (5, {e:-1 for e in combinations(range(4), 2)}, {(0,4):1,(1,4):-1}, (2,0)),
    ]:
        s = dict(core)
        s.update(spokes)
        outcomes = Counter()
        for p in permutations(range(1,n)):
            if p[0]>p[-1]:
                continue
            q=(0,)+p+(0,)
            x=1
            for a,b in zip(q,q[1:]):
                x *= s.get((min(a,b),max(a,b)),0)
            outcomes[x]+=1
        assert (outcomes[1],outcomes[-1])==expected
        print("example", n, "edges", len(s), "positive and negative tours", *expected)


if __name__ == "__main__":
    examples()
    print("n hosts signed mono other template unlisted unlisted_template"
          " other_positive unlisted_positive other_deg2 other_min3")
    observed = []
    necklaces = []
    for n in range(3, 7):
        row, ring = census(n)
        observed.append(row)
        necklaces.append([n]+ring)
        print(*row, flush=True)
    print("n labelled Hamiltonian unbalanced necklaces, all positive / all negative / mixed")
    for row in necklaces:
        print(*row)
    assert necklaces[1][1] and necklaces[1][2] and necklaces[1][3]
    # Compare against the structurally different, rooted C++ computation.
    lines = Path(__file__).with_name("exceptions.txt").read_text(encoding="ascii").splitlines()
    expected = [list(map(int, line.split())) for line in lines if not line.startswith("#")]
    assert observed == expected[:len(observed)]
    assert [row[0] for row in expected] == list(range(3,9))
    assert next(r[0] for r in expected if r[9]) == 5
    assert next(r[0] for r in expected if r[6]-r[9]) == 6
    assert next(r[0] for r in expected if r[11]) == 6
    print("All direct labelled counts agree.")
