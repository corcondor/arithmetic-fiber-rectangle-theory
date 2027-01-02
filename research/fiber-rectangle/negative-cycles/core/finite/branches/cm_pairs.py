"""Exact test on the complete set of pairs of rational singular moduli."""
from collections import defaultdict
from itertools import combinations
from math import comb, gcd, isqrt

# Absolute discriminants. Bilu, Luca and Pizarro-Madariaga, Table 1.
CM = {3: 0, 4: 1728, 7: -15**3, 8: 20**3, 11: -32**3, 12: 54000,
      16: 66**3, 19: -96**3, 27: -12288000, 28: 255**3, 43: -960**3,
      67: -5280**3, 163: -640320**3}


def prime_divisors(z):
    a = abs(z)
    assert a > 0
    n = 2
    while n*n <= a:
        if a % n == 0:
            yield n
            while a % n == 0:
                a //= n
        n += 1
    if a > 1:
        yield a


def pair_test():
    rows = defaultdict(set)
    for a, b in combinations(CM, 2):
        for p in prime_divisors(CM[a]-CM[b]):
            assert p >= 2 and all(p % d for d in range(2, isqrt(p)+1))
            if p < 13:
                continue
            j = CM[a] % p
            assert j == CM[b] % p
            rows[p, j].update([a, b])
    return rows


def coefficient(p, deg):
    # [T^deg] (4T^3 - T/3 + h)^n, ascending in h
    n = (p-1)//2
    row = [0]*(n+1)
    for a in range(n+1):
        b = deg-3*a
        c = n-a-b
        if b >= 0 and c >= 0:
            row[c] += comb(n, a)*comb(n-a, b)*pow(4, a, p)*pow(-3, -b, p)
            row[c] %= p
    return row


def quadratic(row, square, p):
    # Return constant and linear parts, even in the split case.
    return tuple(sum(c*pow(square, k, p) for k, c in enumerate(row[i::2])) % p
                 for i in range(2))


def classify(p, j):
    h2 = (j-1728)*pow(729*j, -1, p) % p
    assert (1-729*h2)*j % p == 1728 % p
    H = quadratic(coefficient(p, p-1), h2, p)
    c, b = quadratic(coefficient(p, p-2), h2, p)
    assert c*b % p == 0
    v2 = (c*c+h2*b*b)*pow(9, -1, p) % p
    return h2, int(H == (0, 0)), v2


def main():
    rows = pair_test()
    print("rational CM values", len(CM), "unordered pairs", comb(len(CM), 2))
    print("p >= 13:", len(rows), "collisions at", len(set(p for p, j in rows)),
          "primes, largest", max(rows)[0])
    print("p j | -D | h^2 supersingular (J/3)^2")
    found, square, total = [], [], 0
    for (p, j), ds in sorted(rows.items()):
        assert ds == {d for d in CM if CM[d] % p == j}
        if j == 0 or j == 1728 % p:
            print(p, j, "|", *sorted(ds), "| excluded")
            continue
        h2, ss, v2 = classify(p, j)
        print(p, j, "|", *sorted(ds), "|", h2, ss, v2)
        if ss:
            total += 1
            assert v2
            if v2 == 12:
                found.append((p, j))
            if (j*j+1) % p == 0:
                square.append((p, j, pow(h2, (p-1)//2, p) == p-1))
    assert found == [(41, 32)] and rows[41, 32] == {11, 28, 67}
    assert square == [(13, 5, False), (41, 32, True), (61, 50, False)]
    assert gcd(CM[28]-CM[11], CM[11]-CM[67]) == 7*13*41
    print("supersingular, j not 0 or 1728:", total)
    print("v^2=12:", found)
    print("j^2=-1 (p, j, h nonsplit):", square)


if __name__ == "__main__":
    main()
