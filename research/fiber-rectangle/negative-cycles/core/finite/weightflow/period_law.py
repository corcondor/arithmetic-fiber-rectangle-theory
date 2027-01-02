"""Polynomial certificate for all protocol scales c >= 16.
The direct computation uses no integration or floating point.
"""
from math import comb
from fractions import Fraction
from functools import cache
from sympy import Poly, symbols, Matrix
from moving import catalan, plain_period

if not __debug__:
    raise RuntimeError("Enable assertions")
z=symbols('z')


@cache
def u(k,j):
    if not j:
        return 1
    if not k:
        return 0
    if k==1:
        return -comb(2*j-2,j-1)//j
    return u(k-1,j)-u(k-2,j-1)


def scaled(m):
    return sum((comb(2*k,k)//2)**2*u(k,m+1-k-2*i)*16**i
               *(k*comb(k+2*i,i)//(k+2*i))*z**(2*(m+1-k-i))
               for k in range(1,m+2) for i in range((m+1-k)//2+1))


def bernstein(p):
    d=p.degree()
    return [sum(int(p.nth(i))*Fraction(comb(j,i),comb(d,i))
                for i in range(j+1)) for j in range(d+1)]


def run():
    b=[scaled(n) for n in range(14)]
    print("Scaled moments 0..3:",b[:4])
    for n in range(1,12,2):
        p=Poly((b[n]-int(n==11)*(8*z)**n)*b[n+2]-b[n+1]**2,z)
        v=bernstein(p)
        assert min(v)>0
        print(n,p.degree(),min(v))
    a=plain_period(catalan(23))
    assert all(a[n]==b[n].subs(z,1) for n in range(len(b)))
    for k in (0,1):
        ds=[int(Matrix(d,d,lambda i,j:a[i+j+k]).det()) for d in range(1,10)]
        print("Shift",k,"first four determinants",ds[:4])
        if not k:
            assert min(ds)>0
        else:
            assert ds[2]==-10587359
    assert all(x*x<l*r for l,x,r in zip(a,a[1:],a[2:]))
    print("PASS")


if __name__=="__main__":
    run()
