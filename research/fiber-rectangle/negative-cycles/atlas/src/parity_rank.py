"""Check the split at order 13 using binary rank, independent of parity_table.cpp.
Run from any directory with the original collision table in ../results.
"""
from collections import Counter
from pathlib import Path
from math import comb
import sys

if not __debug__:
    raise RuntimeError("Run without -O")


def full(rows):
    basis = [0]*len(rows)
    for x in rows:
        while x:
            i = x.bit_length()-1
            y = basis[i]
            if not y:
                basis[i] = x
                break
            x ^= y
        if not x:
            return 0
    return 1


def read_pair(s):
    low, top = map(int, s.split(","))
    assert 0 <= low < 2**55 and 0 <= top < 4096 and top % 2 == 0
    mask = low+(top << 54)
    a = [0]*12
    for j in range(1, 12):
        x = mask & ((1 << j)-1)
        mask >>= j
        a[j] = x
        while x:
            t = x & -x
            a[t.bit_length()-1] |= 1 << j
            x -= t
    assert not mask
    z = full(a)
    return z, full([v ^ (4095 ^ (1 << i)) for i, v in enumerate(a)])


def scan():
    groups = pairs = lost = distinct = central = 0
    hist = Counter()
    hist0 = Counter()
    file = Path(__file__).resolve().parent.parent/"results"/"collisions_13_0_143.txt"
    for line in file.open(encoding="ascii"):
        p = line.split()
        n = int(p[0])
        b = int(p[1])
        assert len(p) == n+12 and n in (2, 3, 4) and b <= 143
        bits = [read_pair(x) for x in p[12:]]
        assert len({x ^ y for x, y in bits}) == 1
        if b == 143:
            central += comb(n, 2)
        for j in range(1 if b == 143 else 2):
            count = sum(row[j] for row in bits)
            groups += 1
            pairs += comb(n, 2)
            lost += count*(n-count)
            distinct += int(0 < count < n)
            hist0[n] += 1
            for t in (count, n-count):
                if t:
                    hist[t] += 1
    assert (pairs, groups, central) == (463808, 462618, 25620)
    assert hist0 == {2:462128, 3:420, 4:70}
    assert sum(hist.values()) == groups+distinct
    assert sum(t*h for t,h in hist.items()) == 925796
    assert sum(comb(t, 2)*h for t, h in hist.items()) == pairs-lost
    print("groups", groups, "pairs", pairs, "central", central)
    print("split", distinct, "separated pairs", lost, "remaining", pairs-lost)
    print("refined sizes among original collisions", sorted(hist.items()))
    print("new V", 12885729886+distinct, "new M", max(hist))
    print("PASS")


if __name__ == "__main__":
    scan()
