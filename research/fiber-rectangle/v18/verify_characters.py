#!/usr/bin/env python3
"""Exact finite checks for the character construction and the four-row case.

Run with Python 3.9+ and the standard library: python3 verify_characters.py
In a column mask a 1 means a minus sign. Row 0 is positive throughout.
Cycles are counted on labelled vertices, even if several masks coincide.
No moment or mixed-coefficient formula is used to count the cycles.
"""
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations
from math import comb, factorial


def check(ok, witness):
    if not ok:
        raise ArithmeticError(witness)


def kernels(r, types):
    """All H_q, indexed by sorted tuples of q masks, repetitions allowed."""
    out = {}
    for q in range(2, r + 1):
        # Start at the first labelled column. Its two adjacent rows fix
        # the orientation. The masks of successive row pairs test the edges.
        paths = [tuple((1 << rows[i-1]) | (1 << rows[i]) for i in range(q))
                 for rows in permutations(range(r), q) if rows[0] < rows[-1]]
        check(2*len(paths) == comb(r, q)*factorial(q), (r, q))
        for cols in combinations_with_replacement(types, q):
            negative = 0
            for tail in permutations(cols[1:]):
                order = (cols[0],) + tail
                for path in paths:
                    mask = 0
                    for i in range(q):
                        mask ^= order[i] & path[i]
                    negative += bin(mask).count("1") % 2
            out[cols] = negative
    return out


def observed(table, support, a, b):
    """Test a single swap, fixing all other members of the support."""
    swap = {a: b, b: a}
    for cols, count in table.items():
        if set(cols) <= support:
            other = tuple(sorted(swap.get(c, c) for c in cols))
            if table[other] != count:
                return False
    return True


def character(x, g):
    return bin(x & g).count("1") % 2


def check_characters(s):
    n = 1 << s
    group = range(n)
    chars = [[character(x, g) for g in group] for x in group]
    # Translation by h preserves distinct rows. On a path of columns all
    # interior sign changes occur twice. Check a reversing h for each pair
    # of distinct endpoint characters on every possible intervening row.
    for x, y in combinations(group, 2):
        h = next(g for g in group if chars[x][g] != chars[y][g])
        for g in group:
            check(chars[x][g] ^ chars[y][g] ^ chars[x][g ^ h] ^ chars[y][g ^ h],
                  (x, y, h, g))

    # Companion products distinguish row 0. The constant character then
    # forces a common row sign on the other n rows. Enumerate every remaining
    # row permutation, keeping a character only if its change is constant.
    lifts = set()
    for p in permutations(group):
        changes = []
        for c in chars:
            bit = c[p[0]] ^ c[0]
            if any(c[p[g]] ^ c[g] != bit for g in group):
                break
            changes.append(bit)
        else:
            for sign in (0, 1):
                lifts.add(tuple(b ^ sign for b in changes))
    affine = {tuple(chars[x][h] ^ sign for x in group)
              for h in group for sign in (0, 1)}
    check(lifts == affine and len(lifts) == 2*n, (s, lifts))
    print(f"s={s}: {comb(n, 2)} endpoint pairs, {len(lifts)} geometric swaps")

    if s == 2:
        flip = (1 << (n + 1)) - 2
        first = [sum(bit << (g+1) for g, bit in enumerate(c)) for c in chars]
        types = sorted(first + [a ^ flip for a in first])
        check(len(set(types)) == 2*n, types)
        table = kernels(n + 1, types)
        sizes = Counter(map(len, table))
        check(sizes == {2: 36, 3: 120, 4: 330, 5: 792}, sizes)
        for a in first:
            check(observed(table, set(types), a, a ^ flip), a)
        print(f"r=5: all {len(table)} kernel entries invariant under four generators")


def matchings(types):
    """Every perfect matching once, with no order on pairs or endpoints."""
    if not types:
        yield ()
        return
    for j in range(1, len(types)):
        for rest in matchings(types[1:j] + types[j+1:]):
            yield ((types[0], types[j]),) + rest


def four_row_actions(types):
    """All row permutations and row signs, modulo global negation."""
    for p in permutations(range(4)):
        for signs in types:
            action = {}
            for c in types:
                v = signs ^ sum(((c >> i) & 1) << j for j, i in enumerate(p))
                action[c] = v ^ 15 if v & 1 else v
            yield action


def check_four():
    types = tuple(range(0, 16, 2))
    table = kernels(4, types)
    actions = list(four_row_actions(types))

    def count(*cols):
        return table[tuple(sorted(cols))]

    for d, expected in [(2, {16: 18, 24: 24}), (3, {16: 12}), (4, {})]:
        tally = Counter()
        tested = 0
        for selected in combinations(types, 2*d):
            support = set(selected)
            for pairs in matchings(selected):
                tested += 1
                independent = True
                for a, b in pairs:
                    fixed = support - {a, b}
                    lift = any(p[a] == b and p[b] == a and all(p[x] == x for x in fixed)
                               for p in actions)
                    obs = observed(table, support, a, b)
                    check(obs == lift, (pairs, a, b, obs, lift))
                    independent &= obs
                if not independent:
                    continue
                values = set()
                for (a, b), (c, e) in combinations(pairs, 2):
                    mixed = (count(a, b, c, e) - count(a, a, c, e)
                             - count(a, b, c, c) + count(a, a, c, c))
                    check(mixed == (16 if a ^ b == c ^ e else 24), pairs)
                    values.add(mixed)
                check(len(values) == 1, (pairs, values))
                tally[values.pop()] += 1
        check(tally == expected, (d, tally))
        print(f"r=4: d={d}, {tested} matchings, independent by mixed value {dict(tally)}")


if __name__ == "__main__":
    check_characters(2)
    check_characters(3)
    check_four()
    print("PASS")
