"""Number of switching-isomorphism classes of signed complete graphs by Burnside."""
from math import factorial
from collections import Counter
from itertools import combinations


def partitions(n,top):
    if not n:
        yield ()
    for k in range(min(n,top),0,-1):
        for p in partitions(n-k,k):
            yield (k,)+p


def fixed(cycle_type):
    p=[]
    for r in cycle_type:
        t=len(p)
        p.extend(list(range(t+1,t+r))+[t])
    pairs=set(combinations(range(len(p)),2))
    orbits=0
    pivots={}
    while pairs:
        i,j=next(iter(pairs))
        z=0
        orbits+=1
        while (i,j) in pairs:
            pairs.remove((i,j))
            z^=(1<<i)^(1<<j)
            i,j=sorted((p[i],p[j]))
        while z:
            h=z.bit_length()
            if h not in pivots:
                pivots[h]=z
                break
            z^=pivots[h]
    # For each admissible switching vector, one free sign per edge orbit.
    # Each invariant switching class contributes exactly 2^n pairs.
    return 1<<(orbits-len(pivots))


def number(n):
    q=factorial(n)
    s=0
    for t in partitions(n,n):
        m=q
        for i,r in Counter(t).items():
            m//=i**r*factorial(r)
        s+=m*fixed(t)
    assert not s%q
    return s//q


if __name__=="__main__":
    for n in range(1,17):
        print(n,number(n))
