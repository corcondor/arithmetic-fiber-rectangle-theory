"""Exact centered theta polynomials at D/C=0. Python 3.10+."""
from fractions import Fraction as F
from pathlib import Path
import sys
from math import factorial as fac
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'eleventh'))
from jets import cyclic, cat, lie


def slope(r):
    return -12*(3*r-4)*(fac(r+1)//r)*fac(r-1)**2


def centered(r,e):
    v=[]
    for i in range(r+1):
        x=F(2*i-r,2)
        v.append(tuple((cat(j)+(e if j==r-2 else 0))*x**(j+1)
                       for j in range(r-1))+(0,0,0))
    return cyclic(v)


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    print("r, weight, L_r, slope, coefficient at degree r+1 (truncated grid)")
    for r,L,_ in lie(10):
        if r<5:
            continue
        for e in (0,1,-1,F(-L,slope(r))):
            a=centered(r,e)
            assert a[:r-1]==(0,)*(r-1) and a[r-1]==L+slope(r)*e
            assert not a[r]
            if not e:
                print(r,2*(2*r+2)*(r-2),L,slope(r),a[r+1])
    print("p, point count including infinity, trace, coefficient of X^(p-1)")
    from math import comb
    for p in (11,13,17):
        n=1+sum((y*y-x**3+x)%p==0 for x in range(p) for y in range(p))
        a=p+1-n
        u=(p-1)//2
        H=0 if u%2 else (-1)**(u//2)*comb(u,u//2)%p
        assert a%p==H
        print(p,n,a,H)


if __name__=='__main__':
    main()
