"""Finite tests for the dimension threshold argument.

Use actual graphs and simple cycles. Tiny instances test construction and
bookkeeping; the asymptotic estimate requires the proof, not these sizes.
Python 3.10+, NetworkX 3.5.
"""
from collections import Counter
from itertools import product, combinations_with_replacement
from math import prod
import networkx as nx

if not __debug__:
    raise RuntimeError("Keep assertions enabled")


def products(A, b):
    return {prod(t) for t in combinations_with_replacement(sorted(A), b)}


def arithmetic():
    # Integer counts for the residue inequality, also when a prime divides P.
    checks = 0
    for A in ({1, 3, 5, 7}, {1, 2, 4, 9, 12}, {2, 5, 10, 15, 19}):
        P = products(A, 3)
        Y = products(A, 2)
        for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
            equal = sum(1 for u in Y for v in Y if (u-v) % p == 0)
            for x in P:
                count = sum(1 for u in Y for v in Y if (x*u*v+1) % p == 0)
                assert count <= equal
                checks += 1
        for x in P:
            assert len({x*u+1 for u in Y}) == len(Y)
    print("residue comparisons", checks)


class Construction:
    def __init__(self):
        self.G = nx.Graph()
        self.G.add_node(0)
        self.cycle_lengths = set()
        self.rank = 0

    def path(self, a, b, length, sign=1):
        for i in range(length):
            y = b if i == length-1 else len(self.G)
            assert y != a and not self.G.has_edge(a, y)
            self.G.add_edge(a, y, sign=sign if not i else 1)
            a = y

    def new(self):
        v = len(self.G)
        self.G.add_node(v)
        return v

    def diamond(self):
        a, b = self.new(), self.new()
        self.path(a, b, 2)
        self.path(a, b, 2)
        self.cycle_lengths.add(4)
        self.rank += 1
        return a, b, 2, 2

    def wrap(self, factors, delta=1, last=False):
        a = v = self.new()
        length = 0
        count = 1
        for x, y, d, value in factors:
            self.path(v, x, 1)
            v = y
            length += d+1
            count *= value
        b = self.new()
        self.path(v, b, 1)
        length += 1
        self.path(a, b, length+2*last, delta)
        self.cycle_lengths.add(2*length + 2*last)
        self.rank += 1
        return a, b, length, count + (0 if last else delta)

    def initial(self, eps):
        a, b = self.new(), self.new()
        self.path(a, b, 1)
        network = (a, b, 1, 1)
        for sign in eps:
            network = self.wrap([network, self.diamond()], sign)
        return network

    def test(self, copies, eps, repeat, remainder):
        d = self.G
        factors = []
        it = iter(eps)
        for _ in range(repeat):
            row = [self.initial(next(it)) for _ in range(max(copies, 1))]
            factors.append(self.wrap(row) if copies else row[0])
        factors += [self.diamond() for _ in range(remainder)]
        _, _, length, value = self.wrap(factors, last=True)
        d.remove_node(0)
        assert nx.is_biconnected(d) and nx.is_bipartite(d)
        assert nx.check_planarity(d)[0] and max(dict(d.degree()).values()) == 3
        assert d.number_of_edges() - len(d) + 1 == self.rank
        lengths, signed = Counter(), Counter()
        for cycle in nx.simple_cycles(d):
            sizes = len(cycle)
            lengths[sizes] += 1
            signed[sizes] += prod(d[a][b]["sign"] for a, b in zip(cycle, cycle[1:]+cycle[:1]))
        assert set(lengths) == self.cycle_lengths
        assert max(lengths) == 2*length+2 and signed[max(lengths)] == value
        return (len(d), self.rank, len(lengths), sum(lengths.values())), value


def graphs():
    tests = circuits = 0
    for s, copies, repeat, remainder in ((2, 0, 3, 2), (3, 0, 2, 1), (2, 4, 1, 1),
                                         (2, 3, 2, 0), (4, 0, 1, 0)):
        group = None
        observed = set()
        for eps in product(tuple(product((1, -1), repeat=s-1)), repeat=repeat*max(copies, 1)):
            c = Construction()
            sizes, value = c.test(copies, eps, repeat, remainder)
            assert group is None or group == sizes
            group = sizes
            tests += 1
            circuits += sizes[-1]
            observed.add(value)
        A = set(range(1, 1 << s, 2))
        above = {x+1 for x in products(A, copies)} if copies else A
        assert observed == {i * 2**remainder for i in products(above, repeat)}
        print("vertices rank dimensions cycles final_sums", *group, len(observed))
    print("signed graphs", tests)
    print("cycles", circuits)


if __name__ == "__main__":
    arithmetic()
    graphs()
    print("PASS")
