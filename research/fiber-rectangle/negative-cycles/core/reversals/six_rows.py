"""Direct sums for the six-row barrier comparison.
Original idea by Yuta Shibahara. Joint research by Yuta Shibahara and AI.
"""
if not __debug__:
    raise RuntimeError("Keep assertions enabled")

from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import prod

def gap(b,s):
    values=Counter(sum(x[:3])-sum(x[3:]) for x in product((-1,1),repeat=6)
                   if prod(x)==(-1)**b)
    values[0]+=s
    qs,counts=zip(*sorted(values.items()))
    n=sum(counts)
    @lru_cache(None)
    def first(unused):
        rest=sum(unused)
        t=n-rest
        if t==n:
            return Q(1)
        current=-sum(a*c for a,c in zip(qs,unused))
        d=t*rest
        ratio=Q(d,d+current) if t else Q(1)
        return ratio*sum(c*first(unused[:j]+(c-1,)+unused[j+1:])
                         for j,c in enumerate(unused) if c)/rest
    return first(counts)

for s in range(1,12,2):
    a,b=gap(0,s),gap(1,s)
    assert a<b
    scale=10**12
    print(s,"1-gamma+/gamma- between scaled integers",
          ((1-a/b)*scale)//1,((1-a/b)*scale)//1+1,"denominator",scale)
