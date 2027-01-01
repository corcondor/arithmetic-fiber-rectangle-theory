"""Finite checks for digits.md. No Diophantine hypothesis is used."""
from collections import Counter
from itertools import product, combinations_with_replacement
from math import prod
from pathlib import Path


def bound(M, R):
    # Sorted divisibility chain. Each record strictly increases the right end.
    records, start, end = [], None, 0
    groups = []
    for j, (a, r) in enumerate(zip(M, R)):
        if a > end:
            if start is not None:
                groups.append((start, end, records))
            start, records = a, []
        if a*r > end:
            records.append(j)
        end = max(end, a*r)
    groups.append((start, end, records))
    W = prod(b//a for a,b,_ in groups)
    P = prod(R)
    assert 1 <= W <= P
    # Endpoints need not be divisible by preceding endpoints.
    assert all(b % a == 0 for a,b,_ in groups)
    cap = 1
    d = len(M)
    kept = set()
    for l,(a,b,records) in enumerate(groups):
        kept.update(records)
        for i,j in zip(records,records[1:]):
            t = M[j]//M[i]
            assert R[i] >= t and M[i]*t == M[j]
            cap *= 1+2*R[i]//t
        if l+1<len(groups):
            cap *= 1+2*d*b//groups[l+1][0]
    cap *= prod(2*r+1 for j,r in enumerate(R) if j not in kept)
    assert cap*W <= 3**d*(1+2*d)**(len(groups)-1)*P
    return cap, W


def audit():
    boxes = vectors = echoed = 0
    for d in range(1,5):
        for M in combinations_with_replacement([1,2,6,12,60],d):
            for R in product((1,2,4), repeat=d):
                cap,W = bound(M,R)
                counts = Counter({0:1})
                for a,r in zip(M,R):
                    nxt = Counter()
                    for v,n in counts.items():
                        for h in range(-r,r+1):
                            nxt[v+h*a] += n
                    counts = nxt
                assert max(counts.values()) <= cap
                assert len(counts) <= (2*d+1)**d*W
                assert sum(counts.values()) == prod(2*r+1 for r in R)
                boxes += 1
                vectors += sum(counts.values())
                echoed += counts[0]-1
    print("full integer boxes", boxes, "vectors", vectors, "nontrivial exact resonances", echoed)


def certified_digits(prec, windows, H):
    # Read the prefixes of certified intervals proved in loops.py.
    entries = Path(__file__).with_name("loops.txt").read_text(encoding="utf-8").splitlines()
    def value(tag):
        v, = [line[len(tag):] for line in entries if line.startswith(tag)]
        assert len(v.split('.')[1]) == prec
        return int(v.replace('.', ''))
    z = [value('zeta(3,) '), value('zeta(5, 3) ')]
    den = 10**prec
    counts = Counter()
    width = sum(k for _,_,k in windows)
    for n in range(1,H+1):
        word = 0
        for i,skip,k in windows:
            lo, hi = [((n*a) << (skip+k))//den for a in (z[i],z[i]+1)]
            assert lo == hi
            word = (word << k) | (lo % (1 << k))
        counts[word] += 1
    print("H", H, "windows (index,skip,length)", windows)
    print("counts by word", *[counts[j] for j in range(1<<width)])
    assert len(counts)==1<<width and sum(counts.values())==H


if __name__ == "__main__":
    audit()
    certified_digits(35, [(0,1,2), (0,19,2), (1,4,2)], 65536)
