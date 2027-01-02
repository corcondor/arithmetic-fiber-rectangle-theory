"""Exact counts of four-label quotients with j=1728. Standard Python 3.10+."""
from itertools import combinations
from math import gcd, isqrt
from fractions import Fraction


def primitive(m):
    for q in range(2, isqrt(2*m)+1):
        for p in range(1, q):
            if gcd(p, q) != 1:
                continue
            g = gcd(2, q-p)
            b, c, d = q*(q-p)//g, (q*q-p*p)//g, q*(q+p)//g
            if d > m:
                continue
            assert 0 < b < c < d
            assert gcd(b, c, d) == 1 and c*(d-b) == 2*d*(c-b)
            assert Fraction(c-b, b) == Fraction(p, q)
            yield b, c, d


def count(m):
    h = n = 0
    for _, _, d in primitive(m):
        a = m//d
        h += a*(m+1) - d*(a*(a+1)//2)
        n += 1
    return n, h


def brute(m):
    return {(a, b, c, d) for a, b, c, d in combinations(range(m+1), 4)
            if (a-c)*(b-d) == 2*(a-d)*(b-c)}


def expand(m):
    for b, c, d in primitive(m):
        for t in range(1, m//d+1):
            for a in range(m+1-t*d):
                yield a, a+t*b, a+t*c, a+t*d


def main():
    if not __debug__:
        raise ValueError("Use assertions")
    for m in range(1, 41):
        data = list(expand(m))
        assert set(data) == brute(m) and len(data) == len(set(data)) == count(m)[1]
    print("direct comparison through m=40 passed")
    print("r m primitive H(m)")
    for m in [2, 3, 4, 5, 6, 7, 8, 9, 10, 20, 50, 100, 1000, 10000, 100000, 1000000]:
        print(m-1, m, *count(m))


if __name__ == "__main__":
    main()
