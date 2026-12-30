"""Exact finite checks for rate.md. Python 3.10+ with assertions enabled.

Use the paths to ordered spectrum tables as positional arguments.
"""
from fractions import Fraction as Q
from math import comb, isqrt
from pathlib import Path
import sys


def R(x):
    return (x-1)*(x-3)*(x-4)


def fifth_floor(value, digits=10):
    """Floor of a nonnegative rational's fifth root to the specified decimals."""
    a = value.numerator*10**(5*digits)//value.denominator
    l, r = 0, 1
    while r**5 <= a:
        r *= 2
    while r > l+1:
        mid = (r+l)//2
        if mid**5 <= a:
            l = mid
        else:
            r = mid
    assert l**5 <= a < (l+1)**5
    z, t = divmod(l,10**digits)
    return f"{z}.{t:0{digits}d}"


def read(paths):
    data = {}
    for path in paths:
        for line in Path(path).read_text().splitlines():
            if not line.strip():
                continue
            a, b = line.split('|')
            p, g, d, h, *u = map(int, a.split())
            w = list(map(int,b.split()))
            assert p not in data and all(1<=x<=p-2 for x in u+w)
            data[p] = len(set(u+w))
    assert data
    ps = [p for p in range(5,max(data)+1)
          if all(p%d for d in range(2,isqrt(p)+1))]
    assert sorted(data)==ps
    return [data[p] for p in ps]


def report(e):
    m = len(e)
    totals = [sum(comb(x,j) for x in e) for j in range(1,5)]
    t1,t2,t3,t4 = totals
    errors = [Q(z,m)-y for z,y in zip(totals,[2,2,Q(4,3),Q(2,3)])]
    d = max(map(abs,errors))
    B = 12*t1-10*t2+6*t3-12*m
    T = 4*t2-12*t3+24*t4
    assert B == sum(map(R,e)) and T == sum(x*R(x) for x in e)
    G = e.count(0)
    H = 12*G+B
    assert H == sum(max(0,R(x)) for x in e)
    print("primes",m,"G B T",G,B,T)
    print("moment errors",*errors,"scaled error fifth power",m*d**5)
    print("m^(1/5) d_m floor",fifth_floor(m*d**5))
    for width in sorted({m,128,64,32},reverse=True):
        rhs = Q(0)
        for k in range(0,m,width):
            block = e[k:k+width]
            rhs += Q(sum(x*R(x) for x in block),max(1,max(block)))
        bound = (rhs-B)/12
        assert 0<=rhs<=H and bound<=G
        print("block width",width,"lower bound",bound,"ceiling",
              -(-bound.numerator//bound.denominator))


def main(paths):
    if not __debug__:
        raise ValueError("Use assertions")
    for x in range(10):
        assert R(x)==-12+12*x-10*comb(x,2)+6*comb(x,3)
        assert x*R(x)==4*comb(x,2)-12*comb(x,3)+24*comb(x,4)
        assert (R(x)<0)==(x==0)
    c5 = Q(625,48*14**4)
    print("C* fifth power",c5,"C* floor",fifth_floor(c5,14))
    e = read(paths)
    for m in sorted({k for k in [93,166,365,548,667,len(e)] if k<=len(e)}):
        report(e[:m])


if __name__=="__main__":
    main(sys.argv[1:] or ['../sixth/spectrum.txt','../seventh/primes.txt','primes.txt'])
