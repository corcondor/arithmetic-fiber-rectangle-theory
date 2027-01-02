"""Integer certificates for a signed moment of the single bracket."""
from functools import lru_cache
from fractions import Fraction as F
from math import comb,isqrt

def bracket(r,Q,seed=None):
    @lru_cache(None)
    def P(s):
        if len(s)==2: return Q(*s)*Q(*s) if seed is None else seed(*s)
        a,b,c,d=s[0],s[1],s[-2],s[-1]
        v=(Q(c,d)-Q(a,d))*P(s[:-1])+(Q(a,d)-Q(a,b))*P(s[1:])
        for j in range(1,len(s)-1):
            h,i,k=s[j-1:j+2]
            v=v+(Q(h,i)-Q(i,k))*P(s[:j]+s[j+1:])
        return v
    v=P(tuple(range(r+1)))
    P.cache_clear()
    return v

class Jet(list):
    def __add__(u,v): return Jet(a+b for a,b in zip(u,v))
    def __sub__(u,v): return Jet(a-b for a,b in zip(u,v))
    def __mul__(u,v): return Jet(sum(u[j]*v[i-j] for j in range(i+1)) for i in range(len(u)))

def at_infinity(r):
    # y=1/(4u) and Y_i=(1-sqrt(1-4iy))/(2y)
    Y=[Jet((i**(j+1)*comb(2*j,j)//(j+1) for j in range(r+1))) for i in range(r+1)]
    @lru_cache(None)
    def Q(a,b):
        t=Y[a]-Y[b]
        return t*t
    v=bracket(r,Q)
    assert not any(v[:r-1]) and v[r]==4*r*r*v[r-1]
    return v[r-1]

class Box(tuple):
    def __new__(cls,l,h): return tuple.__new__(cls,(l,h))
    def __add__(a,b): return Box(a[0]+b[0],a[1]+b[1])
    def __sub__(a,b): return Box(a[0]-b[1],a[1]-b[0])
    def __mul__(a,b):
        x=[i*j for i in a for j in b]
        return Box(min(x),max(x))

class Complex(tuple):
    def __new__(cls,x,y): return tuple.__new__(cls,(x,y))
    def __add__(a,b): return Complex(a[0]+b[0],a[1]+b[1])
    def __sub__(a,b): return Complex(a[0]-b[0],a[1]-b[1])
    def __mul__(a,b): return Complex(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])

def sign4(n):
    # t=n/10. Use sqrt(10)*10^12 times true square roots.
    A=10**12
    def root(m):
        lo=isqrt(abs(m)*A*A)
        z=Box(0,0);v=Box(lo,lo+1)
        return Complex(v,z) if m>=0 else Complex(z,v)
    X=[root(n-10*i) for i in range(5)]
    @lru_cache(None)
    def Q(a,b):
        v=X[a]-X[b]
        return v*v
    low,high=bracket(4,Q)[1]
    C=10**5*A**10
    assert low>0 or high<0
    return (low//C,-(-high//C))

def flipped(r):
    def Q(i,j): return int((i==1)!=(j==1))
    return bracket(r,Q,lambda i,j:(i+j)*Q(i,j))

if __name__=="__main__":
    if not __debug__: raise RuntimeError("Do not disable assertions")
    a=[at_infinity(i) for i in range(1,11)]
    assert a[:7]==[1,-36,1728,144000,35500032,4090576896,-37650421776384]
    print('L',*a)
    b=[flipped(i) for i in range(2,15)]
    assert b==[-2]+[-(i+1) for i in range(3,15)]
    print('Flipped first variation, r=2..14',*b)
    for j,n in enumerate([2,5,10,14,18,22,26,30,35,38]):
        lo,hi=sign4(n)
        assert (lo>0 if j%2==0 else hi<0)
        print(F(n,10),lo,hi)
    for r in range(2,11):
        def value(S):
            def Q(i,j): return int((i in S)!=(j in S))
            return bracket(r,Q,lambda i,j:(i+j)*Q(i,j))
        v=[value({i}) for i in range(1,r)]
        assert v==([-2] if r==2 else [(-1)**j*(r+1)*comb(r-2,j-1) for j in range(1,r)])
        assert value({0,1})==(1 if r==2 else 0)
