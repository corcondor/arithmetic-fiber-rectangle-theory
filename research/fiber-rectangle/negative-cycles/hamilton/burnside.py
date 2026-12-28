"""Count unlabelled complements by Burnside, independently of dirac.cpp.
A vertex orbit has one common residual degree capacity. Only Python 3.10+.
"""
from collections import Counter
from functools import cache
from math import comb, factorial, gcd, prod
import sys


def partitions(n, least=1):
    if not n:
        yield ()
        return
    for i in range(least, n+1):
        for tail in partitions(n-i, i):
            yield (i,) + tail


@cache
def fixed(orbits):
    if not orbits:
        return 1
    (a, limit), *rest = orbits
    # Inside the a-cycle, every allowed cyclic distance consumes degree two,
    # except for the single antipodal orbit when a is even.
    total = 0
    for opposite in range(2 if a % 2 == 0 else 1):
        for k in range((a-1)//2 + 1):
            cap = limit - opposite - 2*k
            if cap < 0:
                break
            total += comb((a-1)//2, k) * outward(a, cap, tuple(rest), ())
    return total


@cache
def outward(a, cap, remaining, done):
    if not remaining or not cap:
        return fixed(tuple(sorted(done+remaining, reverse=True)))
    (b, limit), *tail = remaining
    # Between vertex cycles of lengths a and b there are g edge orbits.
    # Each costs b/g units at each first vertex and a/g at each second.
    g = gcd(a, b)
    hi = min(g, cap//(b//g), limit//(a//g))
    return sum(comb(g, k) * outward(
        a, cap-k*(b//g), tuple(tail), done+((b, limit-k*(a//g)),))
               for k in range(hi+1))


def count(n, degree):
    total = 0
    for lengths in partitions(n):
        stabilizer = prod(k**t * factorial(t)
                          for k, t in Counter(lengths).items())
        total += (factorial(n)//stabilizer *
                  fixed(tuple((a, degree) for a in reversed(lengths))))
    assert total % factorial(n) == 0
    return total//factorial(n)


if __name__ == "__main__":
    highest = int(sys.argv[1]) if len(sys.argv) > 1 else 11
    ref = [1, 2, 4, 11, 34, 156, 1044]
    assert [count(n, n-1) for n in range(1, 8)] == ref
    total = 0
    tests = 0
    for n in range(4, highest+1):
        degree = n-2-n//2
        h = count(n, degree)
        total += h
        tests += h*max(0, n-4)
        print(n, 'maximum complement degree', degree, 'hosts', h)
    print('hosts', total, 'host and length pairs from length 5', tests)
