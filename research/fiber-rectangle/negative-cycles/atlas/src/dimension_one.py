"""Equal-length cycles. Independent small checks and exact interpolation.

For fixed N, A=N-B>B>=1. The map (i,j) -> i^2+j^2 parametrizes
distinct vectors up to an overall translation and sign. The frontier
scan here moves a row out and a column in at each step, keeping the
number of occupied values exactly. No monotonicity of the ratio is used.
"""
from collections import Counter
from fractions import Fraction
from math import comb
from dimension_two import Graph

if not __debug__:
    raise RuntimeError("Keep assertions enabled.")


def weave(a,b=0,length=2):
    g=Graph(3 if b else 2)
    for i,j in enumerate([a,b],1):
        for _ in range(2*j):g.path(0,i,length)
    return g


def direct_single(g):
    """The cycle count has one coordinate. Use the ordinary graph checker."""
    lengths,counts,hist=g.direct(dimension=1,two_connected=False)
    assert len(lengths)==len(counts)==1
    return lengths[0],counts[0],Counter({k[0]:z for k,z in hist.items()})


def small():
    print("A B vertices edges length cycles I V max")
    for a,b in [(1,0),(2,0),(3,0),(4,0),(2,1),(3,1),(3,2),(4,2),(4,3),(5,1),(5,2)]:
        g=weave(a,b)
        length,cycles,hist=direct_single(g)
        formula=Counter(a*a+b*b-i*i-j*j for i in range(a+1) for j in range(b+1))
        assert length==4 and comb(2*a,2)+comb(2*b,2)==cycles
        assert hist==formula and sum(hist.values())==(a+1)*(b+1)
        print(a,b,len(g.adj),len(g.edges),length,cycles,sum(hist.values()),len(hist),max(hist.values()),flush=True)


def frontier(n):
    sq=[i*i for i in range(n+1)]
    counts=Counter()
    for b in range(1,(n-1)//2+1):
        a=n-b
        if b==1:
            counts.update(sq[:a+1])
        else:
            for j in range(b):
                x=sq[a+1]+sq[j]
                assert counts[x]>0
                counts[x]-=1
                if not counts[x]:del counts[x]
        counts.update(sq[i]+sq[b] for i in range(a+1))
        if n<=60:
            assert counts==Counter(sq[i]+sq[j] for i in range(a+1) for j in range(b+1))
        yield a,b,(a+1)*(b+1),len(counts)


def sweep():
    print("N A B target I V exact-ratio-to-8-places")
    for n in (20,40,80,160,320,640,1280,2560):
        rows=list(frontier(n))
        assert all(abs(Fraction(v,i)-Fraction(V,I))<=Fraction(2,b+1)
                   for (a,b,i,v),(A,B,I,V) in zip(rows,rows[1:]))
        for target in (Fraction(1),Fraction(9,10),Fraction(3,4),Fraction(1,2),Fraction(1,4),Fraction(0)):
            # The least crossing works in the proof. Choose the closest
            # attainable ratio to report actual finite-size examples.
            a,b,i,v=min(rows,key=lambda x:abs(Fraction(x[3],x[2])-target))
            print(n,a,b,target,i,v,format(v/i,'.8f'))
    print("PASS")


if __name__=='__main__':
    small()
    sweep()
