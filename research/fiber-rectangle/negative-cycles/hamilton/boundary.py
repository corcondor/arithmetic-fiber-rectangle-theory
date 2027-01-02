"""Integer interval proof for the finite part of the curvature boundary.
Requires recover.py. Run python -B boundary.py with assertions enabled.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
from recover import sine

if not __debug__:
    raise RuntimeError("Enable assertions")

B = 208
D = 1<<B


def prod(iv,jv):
    a,b = iv
    c,d = jv
    values = a*c,a*d,b*c,b*d
    return min(values)>>B,-((-max(values))>>B)


def power(iv,k):
    r = D,D
    while k:
        if k&1:
            r = prod(r,iv)
        iv = prod(iv,iv)
        k >>= 1
    return r


@lru_cache(None)
def s(j,L):
    return sine(j,L,B)


def ratio(iv,jv):
    a,b = iv
    c,d = jv
    assert a>0 and c>0
    return a*D//d,-((-b*D)//c)


def gegen(n,t):
    # [z^(n-2)] (1-2tz+z^2)^(-3/2)
    a = D,D
    b = 3*t[0],3*t[1]
    for m in range(2,n-1):
        x,y = prod(t,b)
        u,v = (2*m+1)*x-(m+1)*a[1], (2*m+1)*y-(m+1)*a[0]
        a,b = b,(u//m,-((-v)//m))
    return b


@lru_cache(None)
def scaled(n,L,terms):
    # Positive common factor omitted. Scale by the first sine^(n-1).
    # Sum one member of each reflected pair. A central mode is zero.
    lo = hi = 0
    a = s(1,L)
    for i,j in enumerate(range(1,L,2)):
        x = s(j,L)
        p = power(ratio(a,x),n-1)
        if i>=terms or p[1]<=2:
            # Monotonicity of sine and |F| <= n(n-1)/2.
            rem = (L//2-i)*p[1]*n*(n-1)//2
            lo -= rem
            hi += rem
            break
        u,v = prod(x,x)
        w,z = prod(prod((D-v,D-u),gegen(n,x)),p)
        lo += w
        hi += z
    if (n//2-1)%2:
        return -hi,-lo
    return lo,hi


def curvature(n,L,terms):
    # Rescale all three sums to the same (smallest) first sine.
    lo = hi = 0
    base = s(1,L+2)
    for j,k in enumerate((1,-2,1)):
        f = scaled(n,L+j,terms)
        t = power(ratio(base,s(1,L+j)),n-1)
        a,b = prod(f,t)
        lo += min(k*a,k*b)
        hi += max(k*a,k*b)
    if lo>0:
        return 1
    if hi<0:
        return -1
    if terms<L:
        return curvature(n,L,terms*2)
    raise AssertionError(("unresolved",n,L,lo,hi))


def J(n):
    if n%2==0:
        return n-4
    return max(1,(n-7)//2)


def small():
    total = 0
    first = []
    for n in range(6,64):
        signs = [curvature(n,L,1) for L in range(1,8*n)]
        total += len(signs)
        j = max(i+1 for i,w in enumerate(signs) if w<0)
        assert j==J(n),(n,j,J(n))
        if n<18:
            first.append(j)
        scaled.cache_clear()
    print("last negatives for orders 6 to 17",*first)
    print("orders 6 to 63, second differences",total)


def medium():
    total = 0
    for n in range(64,512):
        end = n if n%2==0 else (n+1)//2
        assert end-J(n)==4
        z = [curvature(n,L,1) for L in range(J(n),end)]
        assert z == [-1,1,1,1],(n,z)
        total += len(z)
        scaled.cache_clear()
    print("orders 64 to 511, boundary comparisons",total)


def exp_iv(x):
    # Enclose exp(-x), for 0 <= x <= 4.08.
    assert 0 <= x <= F(41,10)
    if not x:
        return 1,1
    a = sum((-x)**j/factorial(j) for j in range(34))
    return a,a+x**34/factorial(34)


def large():
    # Check uniform bounds for n >= 512. Intervals are for the full
    # normalized second difference, with the two reflected modes paired.
    for r,t in ((1,F(-7,2)),(2,F(-13,4))):
        for d in range(4):
            lo = hi = F(0)
            for j,k in enumerate((1,-2,1)):
                z = t+d+j
                tol = z*z/230+F(1,250)
                a = exp_iv(F(51,50)*(2-j)*r)[0]
                b = exp_iv(F(49,50)*(2-j)*r)[1]
                v = [k*x*y for x in (a,b) for y in (z-tol,z+tol)]
                lo += min(v)
                hi += max(v)
            if d:
                assert lo>F(1,50)
            else:
                assert hi<-F(1,50)
            print("large order",r,"offset",d,"bounds in 1e-3",
                  lo*1000//1,-((-hi*1000)//1))


if __name__=="__main__":
    large()
    medium()
    small()
