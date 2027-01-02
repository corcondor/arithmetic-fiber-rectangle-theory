"""Run python3 -B rtrace.py. Python 3.10+ standard library. No compiler needed."""
from collections import Counter
from fractions import Fraction
from math import isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def prime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p)+1))


def R(x):
    return (x-1)*(x-3)*(x-4)


def verify_map():
    # Degree <= 4 after clearing (z-3)^4.
    for z in range(4, 9):
        x = Fraction(4*z,z-3)
        assert (z-3)**4*x*R(x) == 144*z*(z+1)*(z+9)
        assert 3*x/(x-4) == z
    # The tangent Y=4z at (3,12) has third intersection (0,0).
    for z in range(4):
        assert z*(z+1)*(z+9)-(4*z)**2 == z*(z-3)**2


def traces(p):
    squares = [0]*p
    for x in range(p):
        squares[x*x % p] += 1
    a = p-sum(squares[R(x) % p] for x in range(p))
    b = p-1-sum(squares[x*R(x) % p] for x in range(p))
    assert b == p-sum(squares[x*(x+1)*(x+9) % p] for x in range(p))
    assert (p+1-a) % 4 == (p+1-b) % 8 == 0
    assert max(a*a,b*b) <= 4*p
    return a,b


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    verify_map()
    data = {}
    for name in ("sixth/spectrum.txt","seventh/primes.txt","eighth/primes.txt"):
        for line in (ROOT/name).read_text().splitlines():
            left,right = line.split("|")
            p,g,d,h,*u = map(int,left.split())
            roots = set(u).union(map(int,right.split()))
            assert p not in data and all(1 <= j <= p-2 for j in roots)
            data[p] = (g,len(roots))
    assert list(data) == [p for p in range(5,10001) if prime(p)]
    rows = {}
    all_rows,good_rows = Counter(),Counter()
    for p,(g,e) in data.items():
        a,b = traces(p)
        rows[p] = a,b,g,e
        key = (a == 0,b == 0)
        all_rows[key] += 1
        if e == 0:
            good_rows[key] += 1
    print("p <= 10000 excluding 2,3 count",len(data),"good",sum(good_rows.values()))
    print("zero R trace, zero S trace, count, good")
    for key in ((False,False),(True,False),(False,True),(True,True)):
        print(*key,all_rows[key],good_rows[key])
    print("p a b gamma E")
    for p in (7,23,59,61,67,131,191,239,2713):
        print(p,*rows[p])
    assert rows[67] == (4,4,35,2) and rows[131] == (4,4,118,0)
    assert rows[191] == (0,0,165,4) and rows[61] == (6,-2,0,3)
    p = 14407
    assert prime(p) and traces(p) == (156,0)
    lead = dict(tuple(map(int,line.split())) for line in
                (ROOT/"sixth/lead.txt").read_text().splitlines())
    assert lead[p] == 6479
    print("separate point count at",p,"a b",*traces(p),"leading coefficient",lead[p])
    print("run exact.cpp separately for the good-prime test at 14407")


if __name__ == "__main__":
    main()
