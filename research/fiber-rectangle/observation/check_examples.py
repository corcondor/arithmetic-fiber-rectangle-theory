"""Small exact checks for the reading notes. Python 3.10+, no network or packages.

Uses the original integer observation solver from XVII and the labelled
bipartite-cycle counter from XVIII. The proofs are in the reading notes.
"""
from collections import Counter
import csv
from fractions import Fraction
from itertools import combinations, permutations, product
import json
from math import prod
from pathlib import Path
import runpy


ROOT = Path(__file__).resolve().parents[1]


def require(predicate, context):
    if not predicate:
        raise ArithmeticError(context)


def matmul(a, b):
    cols = list(zip(*b, strict=True))
    return [[sum(x*y for x, y in zip(row, col, strict=True))
             for col in cols] for row in a]


def trace_power(a, n):
    p = a
    for _ in range(n-1):
        p = matmul(p, a)
    return sum(row[i] for i, row in enumerate(p))


def phases():
    # I. Compute both sides by different operations, before normalization.
    negative = sum((s*(u-v)*(x-y)) % 2 for s, u, v, x, y in product(range(2), repeat=5))
    w = [[1, 1, 0, 0], [1, 1, 0, 0], [0, 0, 1, 1], [0, 0, 1, -1]]
    purity = Fraction(trace_power(matmul(w, list(zip(*w))), 2), 64)
    require(1-2*purity == Fraction(2*negative, 32) == Fraction(1, 4), "I")
    # II. Zero is absent, never filled in with +1.
    z = [[0, -1, 1], [1, 0, 1], [1, 1, 0]]
    a = [[abs(x) for x in row] for row in z]
    gaps = [trace_power(matmul(a, list(zip(*a))), j) -
            trace_power(matmul(z, list(zip(*z))), j) for j in (2, 3)]
    require(gaps == [0, 12], "II")
    # III. Evaluate the separate losses at theta=1/2.
    t = Fraction(1, 2)
    risk = 2-(4*t**6+3*t**8)/7
    noise = 2-t**6-t**8
    require(risk-noise == Fraction(1, 112), "III")
    return {"purity": str(purity), "T2_T3": gaps, "noise": str(noise),
            "extra_loss": str(risk-noise)}


def k8():
    # IV and VI. Visit every simple undirected cycle once.
    common = {(0, 4), (1, 4), (0, 5), (2, 5), (1, 6), (2, 6)}
    tables = [common | extra for extra in ({(3, 6)}, {(3, 6), (4, 6)}, set(), {(4, 6)})]
    ncv = [[0]*6 for _ in tables]
    degree = [[0]*8 for _ in tables]
    for k in range(3, 9):
        for vertices in combinations(range(8), k):
            for tail in permutations(vertices[1:]):
                if tail[0] > tail[-1]:
                    continue
                cycle = (vertices[0],) + tail
                edges = {tuple(sorted(pair)) for pair in zip(cycle, cycle[1:]+cycle[:1])}
                for i, neg in enumerate(tables):
                    if len(edges & neg) % 2:
                        ncv[i][k-3] += 1
                        if k == 3:
                            for v in cycle:
                                degree[i][v] += 1
    require(ncv[0] == ncv[3] == [26, 110, 336, 840, 1440, 1264], "IV")
    sevens = [degree[i].count(7) for i in (0, 3)]
    corners = [v[0] for v in ncv]
    require(sevens == [1, 2] and corners == [26, 26, 24, 26], "IV, VI")
    return {"fiber_value": ncv[0], "vertices_in_seven": sevens, "corners": corners}


def rings():
    # VIII. Generate cyclic representatives independently of the CSV.
    matrices = {"X": [[783, 7805, 9313], [3991, 9908, 7670], [3120, 3856, 120]],
                "Y": [[783, 1504, 6826], [1504, 9908, 1369], [6826, 1369, 120]]}
    actual = {}
    for word in map("".join, product("XY", repeat=10)):
        if any(word[i:]+word[:i] < word for i in range(1, 10)):
            continue
        p = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
        for x in word:
            p = matmul(p, matrices[x])
        actual[word] = trace_power(p, 1) % 10007
    with (ROOT/"v8/necklaces.csv").open(encoding="utf-8", newline="") as data:
        expected = {r["word"]: int(r["trace_mod_10007"]) for r in csv.DictReader(data)}
    require(actual == expected and len(set(actual.values())) == len(actual) == 108, "VIII")
    return {"necklaces": len(actual), "first_three": list(actual.values())[:3]}


def mod8(analyze):
    example = json.loads((ROOT/"v17/example.json").read_text(encoding="utf-8"))
    result = analyze(**example)
    require(result == json.loads((ROOT/"v17/diagnosis.json").read_text(encoding="utf-8")), "XVII")
    # Enumerate gauge orbits in the fiber without using invariant factors.
    gauge = {tuple(sum(g[j]*col[j] for j in range(4)) % 8
                   for col in zip(*example["B"])) for g in product(range(8), repeat=4)}
    data = {x for x in product(range(8), repeat=5) if 2*(x[3]-x[4]) % 8 == 6}
    reps = set()
    while data:
        x = data.pop()
        reps.add(((x[3]-x[4]) % 8, sum(x[:3]) % 2))
        data.difference_update(tuple((a+b) % 8 for a, b in zip(x, g)) for g in gauge)
    require(reps == set(product((3, 7), (0, 1))) and len(gauge) == 2048, "mod 8 orbits")
    return sorted(reps)


def indices(m):
    return sorted((x for x in range(1 << m) if x & (x-1)), key=lambda x: (bin(x).count("1"), x))


def tests(e, m):
    return tuple(e[0] ^ e[s & -s] ^ e[s & (s-1)] ^ e[s] for s in indices(m))


def canonical(t, m):
    e = [0]*(1 << m)
    for s, y in zip(indices(m), t, strict=True):
        e[s] = y ^ e[s & (s-1)]
    return tuple(e)


def completion(analyze, m):
    n = 1 << m
    b = [[1]*n] + [[(s >> i) & 1 for s in range(n)] for i in range(m)]
    d = [[int(x == 0)+int(x == s)-int(x == (s & -s))-int(x == (s & (s-1)))
          for s in indices(m)] for x in range(n)]
    # This uses the integral condition BD=0, before reducing modulo 2.
    require(not any(map(any, matmul(b, d))), "BD")
    profile = [analyze(b, [row[:j] for row in d], 2)["classes_per_feasible_reading"]
               for j in range(len(indices(m))+1)]
    require(profile == [1 << j for j in reversed(range(n-m))], "Smith profile")
    counts = Counter()
    for e in product(range(2), repeat=n):
        t = tests(e, m)
        rep = canonical(t, m)
        affine = [a ^ b0 for a, b0 in zip(e, rep)]
        for x in range(n):
            predicted = affine[0]
            for i in range(m):
                if x >> i & 1:
                    predicted ^= affine[1 << i] ^ affine[0]
            require(predicted == affine[x], (m, e, x))
        counts[t] += 1
    require(set(counts.values()) == {2**(m+1)} and len(counts) == profile[0], "orbit size")
    # Restrict every affine function to 1, 2, 3 or 4 distinct character labels.
    # Only the zero-sum four-sets should leave a binary ambiguity.
    special = 0
    for k in range(1, 5):
        for labels in combinations(range(n), k):
            readings = {tuple(c ^ ((u & x).bit_count() % 2) for x in labels)
                        for c in (0, 1) for u in range(n)}
            zero_sum = k == 4 and labels[0] ^ labels[1] ^ labels[2] ^ labels[3] == 0
            require(len(readings) == 2**(k-int(zero_sum)), (m, labels))
            special += int(zero_sum)
    require(24*special == n*(n-1)*(n-2), "four-sets")
    return {"classes_after_each_test": profile, "patterns_per_class": 2**(m+1),
            "dependent_four_sets": special}


def k5():
    # Counting all columns via the q-column subset kernel is exact, even when
    # multiple vertices have the same type. Do not iterate through C(36,5) subsets.
    original = runpy.run_path(str(ROOT/"v18/verify_swaps.py"))
    cols = [(1,) + tuple(sign*(-1)**(bin(lam & g).count("1")) for g in range(4))
            for lam in range(4) for sign in (1, -1)]
    table = original["kernels"](cols)
    values, extra, profiles, overlaps = set(), set(), set(), set()
    for e in product(range(2), repeat=4):
        copies = tuple(2*i+1+(s ^ e[i]) for i in range(4) for s in (0, 1))
        values.add(original["vector"](table, copies))
        # Pick the type of multiplicity 2*i+1 in each pair using only the counts.
        chosen = [cols[copies.index(2*i+1)] for i in range(4)]
        j = abs(sum(prod(row) for row in zip(*chosen)))
        require(j == (3 if tests(e, 2)[0] else 5), (e, j))
        extra.add(j)
        # Label by multiplicity so row/column names play no role.
        ordered = [cols[copies.index(k)] for k in range(1, 9)]
        signs = {(a, b): {(x, y) for x, y in combinations(range(5), 2)
                          if v[x]*v[y]*w[x]*w[y] < 0}
                 for (a, v), (b, w) in combinations(enumerate(ordered, 1), 2)}
        profiles.add(tuple(map(len, signs.values())))
        left, right = signs[1, 3], signs[5, 7]
        require(j*j + 4*len(left ^ right) == 25, "rectangle overlap")
        overlaps.add((j, len(left), len(right), len(left & right), len(left ^ right)))
    require(len(values) == 1 and extra == {3, 5}, "K5,36")
    require(len(profiles) == 1 and overlaps == {(5, 6, 6, 6, 0), (3, 6, 6, 4, 4)}, "overlap")
    return {"columns": 36, "common_ncv": values.pop(), "extra": sorted(extra),
            "distinct_pair_count_profiles": len(profiles),
            "J_left_right_both_disagree": sorted(overlaps)}


def positive_completion():
    # Enumerate cyclic vertex orders with the least vertex first. A zero entry
    # means an absent edge. This counts both graphs without using the formulas.
    def counts(cols, complete, lengths):
        def edge(x, y):
            i, j = sorted((x, y))
            return cols[j-5][i] if i < 5 <= j else int(complete)

        graph = [[edge(i, j) for j in range(9)] for i in range(9)]
        out = []
        for k in lengths:
            total = 0
            for vs in combinations(range(9), k):
                if not complete and sum(x < 5 for x in vs)*2 != k:
                    continue
                for tail in permutations(vs[1:]):
                    if tail[0] < tail[-1]:
                        tour = (vs[0],) + tail
                        total += prod(graph[tour[i-1]][tour[i]] for i in range(k)) == -1
            out.append(total)
        return out

    examples = []
    for bit in (0, 1):
        cols = [[1] + [(-1)**((x & a).bit_count() + bit*(a == 1)) for x in range(4)]
                for a in range(4)]
        bip = counts(cols, False, [4, 6, 8])
        full = counts(cols, True, [3, 4, 5, 6])
        w = [prod(row) for row in zip(*cols)]
        disagree = sum(x != y for x, y in combinations(w, 2))
        require(bip == [36, 104, 192] and full == [30, 168, 708, 2480-48*bit], "K9")
        require(2480-full[-1] == 6*2*disagree, "six-cycle weight")
        examples.append({"K5_4": bip, "K9": full, "disagree": disagree})
    return examples


if __name__ == "__main__":
    solver = runpy.run_path(str(ROOT/"v17/hrit.py"))["analyze"]
    examples = {"I-III": phases(), "IV-VI": k8(), "VIII": rings(), "XVII": mod8(solver),
                "XVIII": k5(), "m=2": completion(solver, 2), "m=3": completion(solver, 3),
                "positive_completion": positive_completion()}
    print(json.dumps(examples, ensure_ascii=False, indent=2))
