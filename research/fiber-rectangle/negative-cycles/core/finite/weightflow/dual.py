"""Triangular primitive measurements, both orientations at once.

Use the original deletion recurrence from the rectangle manuscript.
The closed formula enters only the independent right hand side.
"""
from math import comb
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'rectangleperiods'))
from period import cut


def labels(m,D):
    return [j for j in range(2,(D-2)//(m-1)+1,2) if m*j != D]


def axes(m,D,d):
    r = m-1
    e = D-r*d
    assert m>=3 and min(e,d)>=2 and e!=d and e%2==d%2==0
    return r,e,e+d-2


def actual(m,D,d,j):
    """Raw bracket pairing. A-B. At d=2 use only A."""
    r,e,q = axes(m,D,d)
    t = (D-r*j,)+(j,)*r
    assert t[0]>=2
    x = 0
    for h in range(r):
        a = (d,)*h
        b = (d,)*(r-1-h)
        u = a+(q,)+b
        testA = cut((2,)+u,t)-cut(u+(2,),t)
        testB = cut(a+(2,q)+b,t)-cut(a+(q,2)+b,t)
        x += (-1)**(r-1-h)*comb(r-1,h)*(testA-(d!=2)*testB)
    return x


def diagonal(m,D,d):
    r,e,q = axes(m,D,d)
    if d==2:
        return 1-comb(e,d)
    x,y = 1-comb(d,e),1-comb(d,2)
    return (comb(q,d)-comb(q,e))*(x**(r-1)-(x-y)**(r-1))


def verify_cut():
    count = [0]*4
    off = [0]*4
    for m in range(3,11):
        r = m-1
        for D in range(2*m+2, min(140,20*m)+1, 2):
            L = labels(m,D)
            for i,d in enumerate(L):
                e = D-r*d
                case = (2 if d>e else 0)+int(d==2 or e==2)
                a = actual(m,D,d,d)
                assert a==diagonal(m,D,d)!=0,(m,D,d,e,a,diagonal(m,D,d))
                count[case] += 1
                for j in L[i+1:]:
                    a = actual(m,D,d,j)
                    assert a==0,(m,D,d,e,j,a)
                    off[2*int(d>e)+int(j*m>D)] += 1
                cut.cache_clear()
    print("Diagonal (ascending interior, d=2, descending interior, e=2)",count,sum(count))
    print("Upper zeros by orientation ++,+-,-+,--",off,sum(off))
    for m,D in ((3,10),(3,14),(3,20),(4,26)):
        L = labels(m,D)
        print("m D",m,D,"(a,b)",[(d+1,D-(m-1)*d+1) for d in L])
        for d in L:
            print([actual(m,D,d,j) for j in L])
    print("PASS")


if __name__=='__main__':
    verify_cut()
