"""Exact small checks and Taylor coefficients for sparse.pdf. Python 3.10+."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations
from math import factorial, comb, isqrt
from pathlib import Path


def pairs(points):
    """No red pair is allowed. R pairs 0 with 1, 2 with 3, etc."""
    if not points:
        yield ()
        return
    a, *rest = points
    for i, b in enumerate(rest):
        if b != a ^ 1:
            for sub in pairs(rest[:i] + rest[i + 1:]):
                yield ((a, b),) + sub


def components(n, edges):
    # Compute connectivity by merging explicit blocks, independently of the C++ tour walk.
    part = list(range(n))
    for a, b in edges:
        x, y = part[a], part[b]
        if x != y:
            part = [x if v == y else v for v in part]
    return part


def marked(k):
    counts = Counter()
    if k == 0:
        return Counter({(0, 1, 0): 1})
    red = [(2*i, 2*i+1) for i in range(k)]
    path = [(2*i+1, 2*((i+1) % k)) for i in range(k)]
    example = False
    for blue in pairs(range(2*k)):
        part = components(2*k, red + list(blue))
        ind = {x: 1 << i for i, x in enumerate(sorted(set(part)))}
        choices = []
        for mask in range(1 << len(ind)):
            join = [(a, b) for a, b in red if not mask & ind[part[a]]]
            join.extend((a, b) for a, b in blue if mask & ind[part[a]])
            if len(set(components(2*k, path + join))) == 1:
                choices.append(mask)
        # Sum the indicator directly over all loop parities.
        good = sum(all((mask & x).bit_count() % 2 == 0 for mask in choices)
                   for x in range(1 << len(ind)))
        assert good == 1 << (good.bit_length()-1)
        rank = len(ind) + 1 - good.bit_length()
        counts[len(ind), len(choices), rank] += 1
        if k == 4 and len(ind) == 2 and choices == [0, 3] and not example:
            print("two failed single moves succeed together", blue, "masks", choices)
            example = True
    if k == 4:
        assert example
    return counts


def scalar_series(a, b):
    """Truncate a/b at the common order. All operations are exact."""
    ans = []
    for i, x in enumerate(a):
        ans.append((x - sum(ans[i-j]*b[j] for j in range(1, i+1))) / b[0])
    return ans


def times(a, b):
    return [sum(a[i-j]*b[j] for j in range(i+1)) for i in range(len(a))]


def poly(a, x):
    return sum(v*x**j for j, v in enumerate(a))


def tours(k):
    return 1 if k == 0 else 2**(k-1)*factorial(k-1)


def posbound(c, total):
    # Upper bound exp(-c) / sqrt(1-2c) by an even Taylor sum and an integer ceiling.
    sq = 1 / (1 - 2*c)
    scale = 10**32
    fac = F(1 + isqrt((scale**2 * sq.numerator) // sq.denominator), scale)
    return fac * sum((-c)**j / factorial(j) for j in range(25)) - total


def enclose(u, v, rest):
    # Uncomputed numerator and denominator increments satisfy 0 <= du <= dv <= rest.
    assert 0 <= u <= v and rest >= 0 and v > 0
    return (u / (v + rest), (u + rest) / (v + rest))


def decimal(bracket):
    scale = 10**9
    a, b = bracket
    i, j = int(a*scale), -((-b*scale)//1)
    assert 0 <= i <= j < scale
    return f"[0.{i:09d},0.{j:09d}]"


def poisson_series():
    data = Path(__file__).with_name("reconnect.txt").read_text(encoding="ascii")
    table = [Counter() for _ in range(10)]
    for row in data.splitlines():
        if row.startswith('#'):
            continue
        k, j, h, r, m = map(int, row.split())
        assert 0 <= r <= j <= k//2 and r+1 <= h <= 2**r and m > 0
        assert (j, h, r) not in table[k]
        table[k][j, h, r] = m
    total, mix, inv, invmix, mean, solo = [], [], [], [], [], []
    print("cuts matchings connected_no_red independently_enumerated")
    for k, counts in enumerate(table):
        if k <= 6:
            assert marked(k) == counts
        size = sum(counts.values())
        connected = sum((-1)**j*comb(k, j)*tours(k-j) for j in range(k+1))
        print(k, size, connected, k <= 6)
        weight = F(1, factorial(k))
        total.append(weight * size)
        mix.append(weight * sum(m*(1-F(1, 2**r)) for (j, h, r), m in counts.items()))
        inv.append(weight * sum(F(m, h) for (j, h, r), m in counts.items()))
        invmix.append(weight * sum(F(m, h)*(1-F(1, 2**r)) for (j, h, r), m in counts.items()))
        mean.append(weight * sum(m*h for (j, h, r), m in counts.items()))
        solo.append(weight * connected)
    # exp(sum_{k>=2} 2^{k-1} c^k/k), its derivative and the expectation of H.
    assert total[0] == 1 and all(k*total[k] == sum(2**(j-1)*total[k-j]
                  for j in range(2, k+1)) for k in range(1, len(table)))
    assert times(total, solo) == mean
    assert scalar_series(mean, total) == solo
    print("coefficients from degree 0 through degree 9")
    for name, a, b in [("mixed planted", mix, total), ("mixed conditioned", invmix, inv),
                       ("mean return planted", inv, total), ("mean tours planted", mean, total)]:
        print(name, *scalar_series(a, b))
    print("c  mixed planted  mixed conditioned  mean return planted")
    for c in (F(1, 20), F(1, 10), F(1, 5), F(1, 4), F(3, 10)):
        m = poly(total, c)
        tail = posbound(c, m)
        print(c, *(decimal(enclose(poly(a, c), poly(b, c), tail))
                   for a, b in [(mix, total), (invmix, inv), (inv, total)]))


def rank_f2(vs):
    pivots = {}
    for x in vs:
        while x:
            pos = x.bit_length()
            if pos in pivots:
                x ^= pivots[pos]
            else:
                pivots[pos] = x
                break
    return len(pivots)


def labelled(n):
    # All labelled hosts on n vertices, with and without a distinguished Hamilton cycle.
    edges = list(combinations(range(n), 2))
    bit = {e: 1 << i for i, e in enumerate(edges)}
    def tour(v):
        return sum(bit[min(i, j), max(i, j)] for i, j in zip(v, v[1:] + v[:1]))
    ham = [tour((0,) + p) for p in permutations(range(1, n)) if p[0] < p[-1]]
    nc = len(ham)
    assert nc == factorial(n-1)//2
    fixed = ham[0]
    observed = Counter()
    for g in range(1 << len(edges)):
        if g.bit_count() < n:
            continue
        present = [x for x in ham if x & g == x]
        if not present:
            continue
        h = len(present)
        diffs = [x ^ present[0] for x in present]
        rank = rank_f2(diffs)
        if n <= 5:
            # Every edge signing of every Hamiltonian host through order five.
            x = g
            mono = 0
            while True:
                mono += all((y & x).bit_count() % 2 == 0 for y in diffs)
                if not x:
                    break
                x = (x-1) & g
            assert mono * (1 << rank) == 1 << g.bit_count()
        observed[g.bit_count()-n, h, rank] += 1

    # Build planted hosts independently using only optional edges.
    extra = ((1 << len(edges))-1) ^ fixed
    marked_counts = Counter()
    x = extra
    while True:
        seq = [a ^ fixed for a in ham if a & ~(x | fixed) == 0]
        marked_counts[x.bit_count(), len(seq), rank_f2(seq)] += 1
        if not x:
            break
        x = (x-1) & extra
    assert len(marked_counts) == len(observed)
    for key, m in observed.items():
        assert key[1]*m == nc*marked_counts[key]
    assert sum(marked_counts.values()) == 2**(len(edges)-n)
    # At p=1/2 the two ensembles are uniform on their respective host lists.
    def mix(d):
        return sum(m*(1-F(1, 2**r)) for (e, h, r), m in d.items()) / sum(d.values())
    print(n, sum(observed.values()), sum(marked_counts.values()), mix(marked_counts), mix(observed))


if __name__ == "__main__":
    poisson_series()
    print("n, labelled Hamiltonian hosts, hosts containing fixed tour, mixed Q and mixed P at p=1/2")
    for n in range(3, 7):
        labelled(n)
    print("All sparse checks passed.")
