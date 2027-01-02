"""Exact transfer across even row counts. Run with Python 3.11 or newer.
Coefficients after the first appearance use the variable x=(pi*z)^2.
"""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
from functools import cache
import sys

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root/'third'))
from independent import kernel, project, bracket
from higher import witness

if not __debug__:
    raise RuntimeError('Enable assert checks.')


def product(a, b):
    assert len(a)==len(b)
    return [sum(a[i]*b[j-i] for i in range(j+1)) for j in range(len(a))]


def inverse(a):
    assert a[0]==1
    b=[Q(1)]
    for j in range(1, len(a)):
        b.append(-sum(b[i]*a[j-i] for i in range(j)))
    return b


@cache
def factor(k, n):
    sinc=[Q((-1)**i,factorial(2*i+1)) for i in range(n+1)]
    ans=inverse([a*k**(2*i) for i,a in enumerate(sinc)])
    for _ in range(k):
        ans=product(ans,sinc)
    return ans


def cotangent_test(n):
    # Compare the k=2 and k=3 factors with the first and second notes.
    cos=[Q((-1)**i,factorial(2*i)) for i in range(n+1)]
    sinc=[Q((-1)**i,factorial(2*i+1)) for i in range(n+1)]
    assert product(sinc,inverse(cos))==factor(2,n)
    cot=product(cos,inverse(sinc))
    for k in range(2,16):
        # -(x cot x - 1)/2 = sum zeta(2i)(x/pi)^(2i)
        f=factor(k,n)
        assert product(f,inverse(f))==[1]+n*[0]
        for j in range(1,n+1):
            assert 2*j*f[j]==-sum((k**(2*i)-k)*cot[i]*f[j-i] for i in range(1,j+1))
        assert all(x>0 for x in f)
    print('sine quotient and inverse, 2 <= k <= 15, terms through',2*n)


def c(h):
    return Q((-1)**(h//2)*2*h, factorial(h//2-1))


def channel(r,h0,t0,n):
    f=factor(r+1,n)
    out=[c(h0+2*j)*f[j]*t0/c(h0) for j in range(n+1)]
    stripped=product([x/c(h0+2*j) for j,x in enumerate(out)],inverse(f))
    assert stripped==[t0/c(h0)]+[0]*n
    print('order',r,'first row',h0,'coefficient of pi^(h-h0) times fixed class')
    for i,x in enumerate(out):
        print(h0+2*i,x)
    return out


def bulk():
    # Direct old Taylor kernel with variations of the two end positions.
    # Compare against a separate deletion recurrence on the quadratic grid.
    for r in (2,3):
        G=kernel(r+1)
        for a,b in [(3,5),(3,7),(3,9),(5,3),(5,7),(7,3)]:
            if r==2 and a==7:
                continue
            w=(r-1)*a+b
            h=w+r
            D,_=project(G,r,a,b)
            D={j:q for j,q in D.items() if q}
            v=witness(r,a,b)[0]
            assert not any(v[:r-1]) and v[r-1]
            assert v[r]==-(w+r-2)*v[r-1]
            target=Q(2*factorial(r),r+1)*v[r]
            assert D=={h:target}, (a,b,r,D,target)
            print('kernel/grid',r,a,b,h,v[r-1],target)
            if a==3 and b==5:
                z=bracket((5,)+(3,)*(r-1))
                assert c(h)*D[h]/z=={2:-64,3:Q(-12096,25)}[r]


if __name__=='__main__':
    cotangent_test(30)
    bulk()
    channel(1,4,-16,4)
    values=channel(2,10,-64,5)
    assert values==[-64,Q(384,25),Q(-3136,1125),Q(207104,496125),
                    Q(-14776,275625),Q(127088,21049875)]
    channel(3,14,Q(-12096,25),4)
    channel(4,16,Q(352256,15),4)
    print('All propagation and division checks passed.')
