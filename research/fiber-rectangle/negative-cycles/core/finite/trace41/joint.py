"""Signed traces on the two branches exchanged by Frobenius.

Only the *previous* paper supplies CM input. Redo the list from its 13
integer values, with independent tests of the trace and the centralizer.
"""
from itertools import combinations
from math import isqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "branches"))
from cm_pairs import CM, pair_test, classify  # noqa: E402


def norm(d):
    return d if d % 4 else d//4


def representations(d, e, p):
    # Product of the two primitive trace-zero elements lies in Z[pi].
    N = norm(d)*norm(e)
    for b in range(isqrt(N//p)+1):
        a = isqrt(N-p*b*b)
        if a*a+p*b*b != N:
            continue
        if d % 4 and e % 4 and not a % 2:
            continue  # The two halves give an integral trace.
        if b == 0:
            # The only proportional case would put an automorphism of
            # order three on a curve whose j is nonzero.
            assert (p, d, e) == (17, 12, 27)
            continue
        yield a, b


def main():
    rows = pair_test()
    total = 0
    hits, primes, labels, n = [], set(), set(), 0
    print("p j | -D1 -D2 | |a| |b| | h^2 lambda^2 | trace agrees up to sign")
    for (p, j), ds in sorted(rows.items()):
        if j in (0, 1728 % p):
            continue
        h2, ss, v2 = classify(p, j)
        assert h2 and ss and v2
        for d in ds:
            assert CM[d] % p == j and pow(-norm(d), (p-1)//2, p) == p-1
        total += 1
        if p % 4 != 1 or pow(h2, (p-1)//2, p) == 1:
            continue
        assert pow(v2, (p-1)//2, p) == p-1
        primes.add(p)
        labels.add((p, j))
        for d, e in combinations(sorted(ds), 2):
            n += 1
            (a, b), = representations(d, e, p)
            same = (v2*v2-4*a*a) % p == 0
            assert same == ((v2*v2-4*norm(d)*norm(e)) % p == 0)
            print(p, j, "|", d, e, "|", a, b, "|", h2, v2, "|", int(same))
            if same:
                hits.append((p, j, d, e, a, b))
    assert total == 70 and n == 36 and len(primes) == 18
    assert hits == [(17, 8, 27, 163, 7, 16), (41, 32, 11, 28, 6, 1)]
    print("primes, invariants, pairs:", len(primes), len(labels), n)
    print("trace matches:", hits)
    print("trace match and degree p:", [z for z in hits if z[-1] == 1])


if __name__ == "__main__":
    main()
