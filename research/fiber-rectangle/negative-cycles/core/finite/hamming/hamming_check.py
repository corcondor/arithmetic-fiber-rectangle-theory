"""Python 3.10+ standard library. Counts labelled spanning subgraphs, isolates included."""
from collections import Counter
from itertools import combinations, product
from math import comb, prod

if not __debug__:
    raise RuntimeError("Run without -O.")


def columns(h, edges):
    for w in product((1, -1), repeat=h):
        cut = sum((w[i] != w[j]) << k for k, (i, j) in enumerate(edges))
        yield cut, prod(w)  # unequal = positive triangle, equal = negative


def all_graphs(h):
    edges = list(combinations(range(h), 2))
    cols = list(columns(h, edges))
    none = len(edges) + 1
    obs, odd = [], []
    minima, minimal = Counter(), Counter()
    for g in range(1 << len(edges)):
        r = g.bit_count()
        # Signed law on the full set of observed edge bits.
        law = Counter()
        for cut, weight in cols:
            law[cut & g] += weight
        seen = any(law.values())
        # Independent spanning-forest and odd-degree test.
        blocks = [1 << i for i in range(h)]
        parity, forest, children = 0, True, []
        for k, (i, j) in enumerate(edges):
            if g >> k & 1:
                children.append(g ^ (1 << k))
                parity ^= (1 << i) | (1 << j)
                if blocks[i] == blocks[j]:
                    forest = False
                merged = blocks[i] | blocks[j]
                for v in range(h):
                    if merged >> v & 1:
                        blocks[v] = merged
        all_odd = parity == (1 << h) - 1
        # Every proper subset lies in a one-edge deletion.
        prior = min((obs[c] for c in children), default=none)
        obs.append(min(prior, r if seen else none))
        odd.append(min([r if all_odd else none] + [odd[c] for c in children]))
        assert obs[g] == odd[g] and seen == (obs[g] < none)
        assert (seen and prior == none) == (forest and all_odd)
        minima[obs[g]] += 1
        if seen and prior == none:
            minimal[r] += 1
    missing = minima.pop(none)
    print("h", h, "graphs", len(obs), "undetectable", missing)
    print("minimum detectable size", dict(sorted(minima.items())))
    print("minimal full law by edges", dict(sorted(minimal.items())))


for h in (4, 6):
    all_graphs(h)
for r in range(7, 14):
    leaves = 2*r - 13
    edges = [(0, i) for i in range(1, leaves+1)]
    edges += [(i, i+1) for i in range(leaves+1, 14, 2)]
    assert len(edges) == r
    hist = [0]*(r+1)
    for cut, weight in columns(14, edges):
        hist[cut.bit_count()] += weight
    assert hist == [2**(14-r)*(-1)**j*comb(r, j) for j in range(r+1)]
    print("h 14 r", r, "signed histogram", *hist)
