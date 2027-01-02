"""Count edge-minimal strict Dirac hosts by permutation orbits.

A complement with maximum degree D is edge-maximal at that cap iff vertices
of degree less than D form a clique. The deficient set is uniquely defined.
"""
from collections import Counter
from functools import cache
from math import comb, factorial, gcd, prod

from burnside import count, partitions


@cache
def fixed(orbits):
    """Orbit data = (length, remaining degree, exact or upper bound)."""
    if not orbits:
        return 1
    (n, limit, exact), *rest = orbits
    if not exact:
        # Internal edges of all deficient vertices were preassigned.
        return across(n, limit, False, tuple(rest), ())
    ans = 0
    for antipodal in range(2 if n % 2 == 0 else 1):
        for d in range((n - 1) // 2 + 1):
            free = limit - antipodal - 2 * d
            if free < 0:
                break
            ans += comb((n - 1) // 2, d) * across(n, free, True, tuple(rest), ())
    return ans


@cache
def across(n, limit, exact, rest, assigned):
    if not rest or limit == 0:
        if exact and limit:
            return 0
        return fixed(tuple(sorted(assigned + rest)))
    (m, quota, other_exact), *tail = rest
    g = gcd(n, m)
    top = min(g, limit // (m // g), quota // (n // g)) if exact or other_exact else 0
    ans = 0
    for k in range(top + 1):
        new = assigned + ((m, quota - k * (n // g), other_exact),)
        ans += comb(g, k) * across(n, limit - k * (m // g), exact, tuple(tail), new)
    return ans


def centralizer(lengths):
    return prod(k ** t * factorial(t) for k, t in Counter(lengths).items())


def minimal_hosts(n, d):
    ans = []
    for s in range(d + 1):
        # Fix a deficient set of size s, then use S_s x S_(n-s).
        group = factorial(s) * factorial(n - s)
        total = 0
        for low in partitions(s):
            for full in partitions(n - s):
                mult = group // (centralizer(low) * centralizer(full))
                left = [(k, d - s, False) for k in low]
                right = [(k, d, True) for k in full]
                total += mult * fixed(tuple(sorted(left + right)))
        assert total % group == 0
        ans.append(total // group)
    return ans


if __name__ == "__main__":
    for n in range(3, 12):
        d = n - 2 - n // 2
        m = minimal_hosts(n, d)
        print("n", n, "all", count(n, d), "minimal", sum(m), "by deficient size", *m)
