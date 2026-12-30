"""Exact checks on n=k*3**a-1, k=1,2. Run python -B minus.py."""
from math import gcd
from ternary import Poly, Rat
from lift import ordinary


def identities():
    d = Poly([1,0,0,1])
    x = Rat(Poly([0,1])*d)
    w = Rat(Poly([0,1,26,10,17,7,14,7,26,13]), d*d)
    f = Rat(Poly([0,14,21,15,19,6,24,23,3]), d*d*d)
    v = w*w.dx()
    rhs = x*(w*w*v.dx()+(-14)*v*v)
    lhs = x*x*f + 2*(w*w*w)*(x*(x*f.dx()).dx())
    assert lhs.equal(rhs)
    numerator = f.a*Poly([1,0,0,4])
    kept = Poly([v if i%3==2 else 0 for i,v in enumerate(numerator.c)])
    assert kept.c == (Poly([0,0,21,0,0,15,0,0,12])*d).c
    print('Both identities for F checked as polynomials modulo 27.')


def path(n):
    # Recover beta_j=B_j/(j+1) using B to sufficient precision.
    mod=27*(n+1)
    if mod%2==0:
        mod //= 2
    b,cube=ordinary(n,mod)
    c=[0]
    weight=[0]
    for j in range(1,n+1):
        t=gcd(mod,j+1)
        assert b[j-1]%t==0
        beta=b[j-1]//t*pow((j+1)//t,-1,27)%27
        value=beta+2*sum(weight[i]*cube[j-i-1] for i in range(1,j))
        c.append(value%27)
        if j<n:
            t=gcd(n-j,j+1)
            weight.append(c[j]*j*j*((j+1)//t)*pow((n-j)//t,-1,27)%27)
    return c[n]


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    identities()
    for a in range(2,8):
        for k in (1,2):
            n=k*3**a-1
            v=path(n)
            assert v==(18 if k==1 else 9)
            print('n',n,'normalized path residue',v,'mod 27')
