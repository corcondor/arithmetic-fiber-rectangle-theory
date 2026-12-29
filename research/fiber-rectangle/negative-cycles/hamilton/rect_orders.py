"""Finite checks for rect_orders.tex. Python 3.10+, standard library.

The recurrence works on the full matching basis restricted to nonzero entries.
In particular the transition has no access to the signs of the circles.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import comb, factorial, prod
from random import Random

from odd_identity import matchings


def number(host, m):
    return factorial(m) if host == "B" else prod(range(1, 2*m, 2))


def pairings(host, m):
    if host == "B":
        for col in permutations(range(m, 2*m)):
            yield tuple(enumerate(col))
    else:
        yield from matchings(tuple(range(2*m)))


def mask(edges):
    return sum(1 << v for e in edges for v in e)


def clean(d):
    return {key: x for key, x in d.items() if x}


def reduce_rows(rows, p=1009):
    # Nonzero minors over F_p certify lower bounds on rational ranks.
    basis = {}
    for row in rows:
        u = row.copy()
        while u:
            i = min(u)
            if i not in basis:
                v = pow(u[i], -1, p)
                basis[i] = {j: v*x % p for j, x in u.items()}
                break
            a = u[i]
            for j, x in basis[i].items():
                z = (u.get(j, 0)-a*x) % p
                if z:
                    u[j] = z
                else:
                    u.pop(j, None)
    return len(basis)


class Space:
    def __init__(self, host, m):
        self.host, self.m = host, m
        self.pm = list(pairings(host, m))
        self.size = len(self.pm)
        assert self.size == number(host, m)
        idx = {row: i for i, row in enumerate(self.pm)}
        self.switch = [[] for _ in self.pm]
        self.coords = {}
        self.circles = []
        self.bits = []
        self.step = {}
        for i, row in enumerate(self.pm):
            for X in combinations(row, 2):
                (a, b), (c, d) = X
                for u, v in (((a, c), (b, d)), ((a, d), (b, c))):
                    Y = tuple(sorted((tuple(sorted(u)), tuple(sorted(v)))))
                    key = tuple(sorted((X, Y)))
                    j = idx.get(tuple(sorted(set(row).difference(X).union(Y))))
                    if j is None:
                        assert host == "B"
                        continue
                    if key not in self.coords:
                        self.coords[key] = len(self.circles)
                        self.circles.append(key)
                        self.bits.append(mask(X))
                    C = self.coords[key]
                    self.switch[i].append((C, j))
                    self.step[i, C] = j
        assert len(self.circles) == (comb(m, 2)**2 if host == "B" else 3*comb(2*m, 4))
        assert all(self.step[j, C] == i for (i, C), j in self.step.items())

    def indicators(self, d):
        rows = defaultdict(dict)
        for i, M in enumerate(self.pm):
            for u in combinations(M, d):
                rows[u][i] = 1
        yield from rows.values()

    def contrasts(self, r):
        for i, nbr in enumerate(self.switch):
            for chosen in combinations([C for C, j in nbr if i < j], r):
                if self.support(chosen).bit_count() != 4*r:
                    continue
                row = {i: 1}
                for C in chosen:
                    row.update({self.step[v, C]: -w for v, w in row.items()})
                assert len(row) == 2**r
                yield row

    def support(self, T):
        u = 0
        for C in T:
            u |= self.bits[C]
        return u

    def ranks(self):
        for r in range(1, self.m//2+1):
            A, D = list(self.indicators(r-1)), list(self.contrasts(r))
            # Check orthogonality over Z first, then certify both dimensions.
            for x in D:
                assert all(sum(v*y.get(i, 0) for i, v in x.items()) == 0 for y in A)
            a, d = reduce_rows(A), reduce_rows(D)
            assert a+d == self.size
            print(self.host, self.m, "r", r, "ranks", a, d, "sum", self.size)

    def bad(self, neg):
        return [c for c, (X, Y) in enumerate(self.circles)
                if sum(e in neg for e in X+Y) % 2]

    def profile(self, neg):
        bad = self.bad(neg)
        return [1, len(bad)] + [sum(self.support(t).bit_count() == 4*j
                                    for t in combinations(bad, j))
                                for j in range(2, self.m//2+1)]

    def apply(self, vec, height):
        # Each transition applies the sign-independent contrast projector
        # (|i>-|j>)(<i|-<j|)/2 between adjacent admissible register layers.
        out = defaultdict(int)
        for (T, i), amp in vec.items():
            used = self.support(T)
            for c, j in self.switch[i]:
                if c in T:
                    R = tuple(y for y in T if y != c)
                elif len(T) < height and not used & self.bits[c]:
                    R = tuple(sorted(T+(c,)))
                else:
                    continue
                out[R, i] += amp/2
                out[R, j] -= amp/2
        return clean(out)

    def series(self, f, height, limit, profile):
        # The initial vector f is unnormalized. Keep <f|v(g)> = size.
        v = [{((), i): Q(x) for i, x in enumerate(f)}]
        E = [Q(0)]
        for order in range(1, limit+1):
            w = defaultdict(int, self.apply(v[-1], height))
            e = -sum((w.get(((), i), 0)*x for i, x in enumerate(f)), Q(0))/self.size
            if order % 2:
                assert e == 0
            E.append(e)
            for k in range(1, order+1):
                if E[k]:
                    for key, x in v[order-k].items():
                        w[key] += E[k]*x
            assert not sum(w.get(((), i), 0)*x for i, x in enumerate(f))
            u = {(T, i): x/max(1, len(T)) for (T, i), x in w.items() if x}
            assert all((order-len(T)) % 2 == 0 and
                       len(T) <= min(height, order) and profile[len(T)]
                       for T, i in u)
            if order <= height:
                leading = sum((x*x for (T, i), x in u.items() if len(T) == order), Q(0))
                assert leading == 2**order*number(self.host, self.m-2*order)*profile[order]
            v.append(u)
        return E

    def energy_test(self, neg, name, limit):
        profile = self.profile(neg)
        f = [(-1)**sum(e in neg for e in M) for M in self.pm]
        E = [Q(0)]*(limit+1)
        coeffs = []
        for r in range(1, self.m//2+1):
            old, E = E, self.series(f, r, limit, profile)
            assert old[:2*r] == E[:2*r]
            delta = E[2*r]-old[2*r]
            count = number(self.host, self.m-2*r)
            assert delta == -Q(r*2**r*count*profile[r], self.size)
            if not profile[r]:
                assert E == old
            coeffs.append(str(delta))
        print(self.host, self.m, name, "profile", *profile[1:],
              "energy differences", *coeffs, "through order", limit)
        return profile, coeffs

    def complete_scan(self):
        # Normalize at one vertex of K_6 or in the first row and column of K_4,4.
        edges = sorted(set(e for M in self.pm for e in M if e[0] and
                           (self.host == "K" or e[1] != self.m)))
        by_degree = Counter()
        A = [list(self.indicators(d)) for d in range(self.m)]
        ranks = [reduce_rows(a) for a in A]
        for bits in range(1 << len(edges)):
            neg = {e for j, e in enumerate(edges) if bits >> j & 1}
            f = {i: (-1)**sum(e in neg for e in M) for i, M in enumerate(self.pm)}
            degree_mod_p = next(d for d in range(self.m)
                                if reduce_rows(A[d]+[f]) == ranks[d])
            p = max(j for j, v in enumerate(self.profile(neg)) if v)
            assert min(degree_mod_p, self.m//2) == p
            by_degree[degree_mod_p, p] += 1
        print(self.host, self.m, "anchored counts (degree mod 1009, packing)",
              sorted(by_degree.items()))

def laurent_rectangles():
    # Four by four arithmetic table A[i,j] = i*j. Compare the direct
    # matching-state contrasts as Laurent polynomials with the local formula.
    space = Space("B", 4)
    exp = [sum(i*(j-4) for i, j in M) for M in space.pm]
    defects = [sum(i*(j-4) for i, j in X)-sum(i*(j-4) for i, j in Y)
               for X, Y in space.circles]
    hist = Counter(abs(x) for x in defects)
    assert hist == {1: 9, 2: 12, 3: 6, 4: 4, 6: 4, 9: 1}
    print("arithmetic table i*j, absolute mixed differences", sorted(hist.items()))
    for j in (1, 2):
        observed, predicted = Counter(), Counter()
        for row in space.contrasts(j):
            for a, x in row.items():
                for b, y in row.items():
                    observed[exp[a]-exp[b]] += x*y
        sq = 0
        for T in combinations(range(len(defects)), j):
            if space.support(T).bit_count() != 4*j:
                continue
            f = {0: factorial(4-2*j)}
            for c in T:
                R = defects[c]
                h = Counter()
                for a, x in f.items():
                    h[a] += 2*x
                    h[a+R] -= x
                    h[a-R] -= x
                f = h
            predicted.update(f)
            sq += prod(defects[c]**2 for c in T)
        assert clean(observed) == clean(predicted)
        for d in range(2*j+1):
            got = sum(t**d*x for t, x in observed.items())
            expected = (-1)**j*factorial(d)*factorial(4-2*j)*sq if d == 2*j else 0
            assert got == expected
        if j == 1:
            assert all(-observed[k]//2 == hist[k] for k in range(1, 10))
        val = []
        for q in (2, 4):
            # Evaluation at a primitive second or fourth root of unity, real part.
            proj = sum(x*((1, -1) if q == 2 else (1, 0, -1, 0))[t % q]
                       for t, x in observed.items())
            val.append(-Q(j*proj, 2**j*space.size))
        print("j", j, "squared-defect products", sq, "energy at pi and pi/2",
              *map(str, val))
    assert {d % 2 for d in defects} == {0, 1}


def large_examples():
    # DP over vertex sets counts actual four-circles, independently of matchings.
    n = 12
    neg = {(0, 1), (2, 3), (4, 5)}
    bad = []
    for vertices in combinations(range(n), 4):
        signs = [(-1)**sum(e in neg for e in M) for M in matchings(vertices)]
        for a, b in combinations(signs, 2):
            if a != b:
                bad.append(sum(1 << i for i in vertices))
    d = Counter({0: 1})
    for mask in bad:
        d.update({u | mask: count for u, count in d.items() if not u & mask})
    profile = [sum(v for u, v in d.items() if u.bit_count() == 4*r) for r in (1, 2, 3)]
    assert profile[-1] == factorial(6)
    print("K 6 three profile", *profile, "sixth order prediction",
          -Q(3*8*profile[2], number("K", 6)))

    # The six-vertex counterexample is certified over Q by an explicit
    # alternating sum annihilating every degree-one function.
    n = 6
    neg = {(0, 3), (1, 4)}
    vals = Counter()
    witness = 0
    for pi in permutations(range(3)):
        M = tuple((i, 3+pi[i]) for i in range(3))
        w = (-1)**sum(pi[i] > pi[j] for i, j in combinations(range(3), 2))
        for e in M:
            vals[e] += w
        witness += w*(-1)**sum(e in neg for e in M)
    assert all(x == 0 for x in vals.values()) and abs(witness) == 4
    print("K 3 degree-two alternating witness", witness)


def hidden_contrast():
    # At most two disjoint changes are available on four matched edges.
    # These two signs have different ordinary degree even though both
    # have two disjoint bad rectangles. Certify the upper and lower bounds.
    space = Space("B", 4)
    for neg in ({(0, 4), (1, 5)}, {(0, 4), (1, 5), (2, 6)}):
        assert space.profile(neg)[2] > 0
        x = 0
        for M in space.pm:
            w = (-1)**sum(M[i][1] > M[j][1] for i, j in combinations(range(4), 2))
            x += w*(-1)**sum(e in neg for e in M)
        assert bool(x) == (len(neg) == 3)
        print("B 4 negative diagonal edges", len(neg), "alternating sum", x)

def run():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    laurent_rectangles()
    large_examples()
    hidden_contrast()
    for host in ("K", "B"):
        for m in range(2, 5 if host == "K" else 6):
            space = Space(host, m)
            space.ranks()
            if (host, m) in (("B", 4), ("K", 3)):
                space.complete_scan()
            if m != 4:
                continue
            edges = sorted(set(e for M in space.pm for e in M))
            rng = Random(1234)
            cases = [("empty", set()), ("single", {edges[0]}),
                     ("two", set(space.pm[0][:2])),
                     ("star", set(edges[:3])),
                     ("random", {e for e in edges if rng.randrange(2)})]
            if host == "K":
                cases.append(("triangle", set(combinations(range(3), 2))))
            for name, mat in cases:
                space.energy_test(mat, name, 8)
    sp = Space("B", 6)
    sp.energy_test({(0, 6), (1, 7), (2, 8)}, "three", 6)
    sp.energy_test({(0, 6), (1, 7)}, "two", 6)


if __name__ == "__main__":
    run()
