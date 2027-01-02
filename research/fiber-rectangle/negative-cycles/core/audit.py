"""Independent small checks using labelled edge subsets, including digons."""

from functools import lru_cache
from itertools import combinations
from random import Random
from reduce import Core, collapse, example, reduce_graph
from threshold import clique

if not __debug__:
    raise RuntimeError("Run without -O")


def raw(k, edges):
    """Return a direct minimum over cuts and a packing maximum.

    Use *all* negative even-degree edge sets with at most k edges. A
    disconnected one contains a negative component. Every simple cycle
    is included, so these extra sets have no effect on the maximum.
    """
    by_edge = [[] for _ in edges]
    bits = [(1 << i) ^ (1 << j) for i, j, _ in edges]
    f = sum(1 << i for i, e in enumerate(edges) if e[2] < 0)
    opt = min(
        sum(((c & x).bit_count() + int(e[2] < 0)) % 2 for x, e in zip(bits, edges))
        for c in range(1 << (k - 1))
    )
    for size in range(1, k + 1):
        for ids in combinations(range(len(edges)), size):
            mask = 0
            odd = 0
            for i in ids:
                mask |= 1 << i
                odd ^= bits[i]
            if odd or not ((mask & f).bit_count() & 1):
                continue
            for i in ids:
                if f >> i & 1:
                    by_edge[i].append(mask)

    @lru_cache(None)
    def visit(available):
        choices = available & f
        if not choices:
            return 0
        bit = choices & -choices
        result = visit(available ^ bit)
        for c in by_edge[bit.bit_length() - 1]:
            if c & available == c:
                result = max(result, 1 + visit(available ^ c))
                if result == choices.bit_count():
                    break
        return result

    return opt, visit((1 << len(edges)) - 1)


def audit():
    rng = Random(789522)
    cases = changed = cancelled = 0
    for k in range(1, 5):
        for _ in range(110):
            s = clique(k, rng.getrandbits(k * (k - 1) // 2))
            edges = [(i, j, s[i][j]) for i, j in combinations(range(k), 2)]
            spokes = [[] for _ in range(k)]
            for _ in range(rng.randint(1, 10)):
                i = rng.randrange(k)
                t = rng.choice((-1, 1))
                edges.append((i, k, t))
                spokes[i].append(t)
            b = tuple(map(sum, spokes))
            offset = sum((len(r) - abs(z)) // 2 for r, z in zip(spokes, b))
            graph = Core(s, b, offset)
            shrunk = graph.absorb()
            changed += len(shrunk.b) < k
            cancelled += offset > 0
            a = raw(k + 1, edges)
            assert graph.values() == shrunk.values() == a
            cases += 1
    print(
        "labelled multigraphs", cases, "with absorption", changed, "with opposite pairs", cancelled
    )


def paths():
    for f, routes in (
        ("01 12", "031 142"),
        ("01 23", "041 243"),
        ("01 12 23", "031 1402 243"),
        ("01 12 34", "0231 142 304"),
        ("01 12 02", "031 142 0432"),
    ):
        seen = set(f.split())
        for xy, p in zip(f.split(), routes.split()):
            assert xy == p[0] + p[-1] and len(set(p)) == len(p)
            for a, b in zip(p, p[1:]):
                e = "".join(sorted((a, b)))
                assert e not in seen
                seen.add(e)
    print("all five elementary path lists verified")


def sparse():
    # A signed matching as the internal negative graph. Switch the input
    # heavily to test recovery from a near-optimal star representative.
    rng = Random(508)
    for h in (3, 4):
        n = h + 49
        for swap in (False, True):
            s = [list(row) for row in example(h, 49, swap)]
            for j in range(h, n - 1, 2):
                s[j][j + 1] = s[j + 1][j] = -1
            expected = collapse(s, list(range(h))).values()
            assert expected == (24 * (h + 1) + (2 if h == 3 else 4), 24 * (h + 1) + h - 2)
            for _ in range(4):
                spin = [rng.choice((-1, 1)) for _ in range(n)]
                a = tuple(
                    tuple(v * spin[i] * spin[j] for j, v in enumerate(row))
                    for i, row in enumerate(s)
                )
                assert reduce_graph(a).values() == expected
    print("16 switched signed cliques with nonempty internal negative matching verified")


if __name__ == "__main__":
    paths()
    audit()
    sparse()
