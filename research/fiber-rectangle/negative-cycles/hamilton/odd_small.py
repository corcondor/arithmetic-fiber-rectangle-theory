"""Odd-order total, the four finite cases. Python 3.10+, standard library only.

No graph tables, isomorphism packages, compiler or external files.
All arithmetic is integral. Assertion failures signal a failed check.
"""

from itertools import chain, combinations, permutations, product
from math import factorial


def canonical(rows):
    # An ordinary graph, with bit j of rows[i] indicating adjacency.
    groups = {}
    for i, row in enumerate(rows):
        groups.setdefault(row.bit_count(), []).append(i)
    options = (permutations(groups[d]) for d in sorted(groups))
    return min(tuple(sum(((rows[i] >> j) & 1) << b
                         for b, j in enumerate(order)) for i in order)
               for parts in product(*options)
               for order in [tuple(chain.from_iterable(parts))])


def extend(graphs, r):
    out = set()
    for g in graphs:
        for a in range(1 << r):
            rows = tuple(g[i] | (((a >> i) & 1) << r) for i in range(r))
            out.add(canonical(rows + (a,)))
    return out


def transform(z):
    # Unnormalized Walsh transform.
    step = 1
    while step < len(z):
        for i in range(0, len(z), 2*step):
            for j in range(i, i+step):
                x, y = z[j], z[j+step]
                z[j], z[j+step] = x+y, x-y
        step *= 2


def all_sums(g):
    # All edges at 0 positive, including the one to the new last vertex.
    # The ordinary graph g describes negative edges on 1,...,n-2.
    m = len(g)+1
    s = [[1]*m for _ in range(m)]
    for i, r in enumerate(g, 1):
        for j in range(1, m):
            s[i][j] = 1-2*((r >> (j-1)) & 1)
    z = [0]*(1 << (m-1))
    twice = 0
    for a in range(m):
        dp = [[0]*m for _ in range(1 << m)]
        dp[1 << a][a] = 1
        for mask in range(1 << m):
            if not (mask & (1 << a)):
                continue
            for b in range(m):
                w = dp[mask][b]
                if not w:
                    continue
                if a < b:
                    # Close the path via the new last vertex.
                    z[((1 << a) | (1 << b)) >> 1] += w
                if mask.bit_count() >= 3 and mask & -mask == 1 << a:
                    # Close directly at the least old vertex, in both directions.
                    twice += w*s[b][a]
                rest = ((1 << m)-1) ^ mask
                while rest:
                    bit = rest & -rest
                    c = bit.bit_length()-1
                    dp[mask | bit][c] += w*s[b][c]
                    rest ^= bit
    assert twice % 2 == 0
    z[0] = twice//2
    transform(z)
    return z


def check(n, graphs):
    full = (1 << (n-2))-1
    allneg = tuple(full ^ (1 << i) for i in range(n-2))
    counts = [factorial(n)//(2*k*factorial(n-k)) for k in range(3, n+1)]
    target = sum(counts)-2*sum(counts[::2])
    hit = 0
    gap = sum(counts)+1
    for g in graphs:
        for row, value in enumerate(all_sums(g)):
            assert (value-target) % 2 == 0
            loss = (value-target)//2
            assert loss >= 0
            assert (loss == 0) == (g == allneg and row == full)
            if loss:
                gap = min(gap, loss)
            else:
                hit += 1
    assert hit == 1
    print(n, len(graphs), len(graphs)*(full+1), sum(counts[::2]), hit, gap)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print("n bases extensions maximum hits next_gap")
    graphs = {()}
    for r in range(7):
        graphs = extend(graphs, r)
        if r % 2 == 0:
            check(r+3, graphs)


if __name__ == "__main__":
    main()
