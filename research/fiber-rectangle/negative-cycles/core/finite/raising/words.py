"""A word with complete leading invisibility, and two independent higher readouts.
No packages. The 7 outer brackets in this example are ordinary brackets.
"""
from fractions import Fraction
from functools import cache
from itertools import permutations
from math import comb,factorial,prod
from collections import Counter
if not __debug__:raise RuntimeError('Use Python with asserts enabled.')

def sign(order):
    return (-1)**sum(i>j for h,i in enumerate(order)for j in order[h+1:])

def outer(n):
    # For a left subset, those letters keep order; the right ones reverse.
    z=[0]*(n+1)
    for bits in range(1<<n):
        left=[i for i in range(n)if (bits>>i)&1]
        right=[i for i in range(n-1,-1,-1)if not (bits>>i)&1]
        z[len(left)]+=(-1)**len(right)*sign(left+right)
    return z

def mass(X,A):
    ans=0
    for j,u in enumerate(X):
        B=X[:j]+X[j+1:]
        ans+=A[j]*u**7*prod(y-x for l,x in enumerate(B) for y in B[l+1:])
    return ans

def direct(X):
    # Alternating assignment of 0,...,6 to ordinary commutators.
    z=0
    for h in permutations(range(7)):
        v=[i**7 for i in X]
        for l,a in enumerate(h[::-1],1):
            v=[X[i]**a*v[i+1]-X[i+l]**a*v[i]for i in range(len(v)-1)]
        z+=sign(h)*v[0]
    return z

@cache
def coord(j):
    if j==0:return (0,)*23
    v=[j]
    for l in range(1,23):
        v.append(sum(v[i]*v[l-1-i]for i in range(l))-9*v[l-1])
    return tuple(v)

def mul(a,b):
    return tuple(sum(a[k]*b[i-k]for k in range(i+1))for i in range(23))
def diff(a,b):return tuple(i-j for i,j in zip(a,b))

def grid(A):
    X=[diff(coord(j+1),coord(j))for j in range(8)]
    out=[0]*23
    for j,u in enumerate(X):
        B=X[:j]+X[j+1:]
        v=(A[j],)+(0,)*22
        for _ in range(7):v=mul(v,u)
        for l,x in enumerate(B):
            for y in B[l+1:]:v=mul(v,diff(y,x))
        for i,s in enumerate(v):out[i]+=s
    return out

def test_selector():
    for r in range(1,6):
        n=tuple(3*i+1 for i in range(r))
        orders=list(permutations(range(r)))
        def pos(order):
            v=[0]*r
            for a,i in enumerate(order):
                v[i]=sum(n[h]for h in order[:a])
            return tuple(v)
        points=list(map(pos,orders))
        mass0=[sum((j+1)**(k+1)*(-1)**k for k,j in enumerate(p))for p in orders]
        def moments(exps):
            return sum(w*prod(u**a for u,a in zip(pt,exps)) for w,pt in zip(mass0,points))
        mom=cache(moments)
        for ref,value,pt in zip(orders,mass0,points):
            poly={(0,)*r:1}
            for k in range(r-1):
                t=sum(n[j] for j in ref[:k])
                for i in ref[k+1:]:
                    nxt=Counter()
                    for a,v in poly.items():
                        m=list(a);m[i]+=1
                        nxt[tuple(m)]+=v
                        if t:nxt[a]-=v*t
                    poly=nxt
            flat=sum(v*mom(a) for a,v in poly.items())
            div=sum(v*prod(b**i for b,i in zip(pt,a))for a,v in poly.items())
            assert div and flat==div*value
        print('recovered',len(orders),'masses using moments through',comb(r,2))

if __name__=='__main__':
    A=outer(7)
    X=(1,2,3,4,5,6,7,8)
    assert direct(X)==mass(X,A)!=0
    print('gap coefficients',A,'direct word',direct(X))
    vals=grid(A)
    assert not any(vals[:21])
    assert vals[21]==2**21*72*prod(map(factorial,range(1,7)))
    assert vals[22]==-(28+42)*vals[21]
    print('grid at 21 and 22',vals[21:])
    T=(1,2,3,4,5,6,7,8)
    C=(7,-3,1,11,10,3,-2,0)
    y=[0]*14
    for h in permutations(range(8)):
        val=mass(tuple(T[i]for i in h),A)
        b=sum(T[i]*C[j]for k,i in enumerate(h)for j in h[k+1:])
        z=val
        for l in range(len(y)):
            y[l]+=z
            z*=b
    assert not any(y[:9])
    print('first nonzero mixed order',next(i for i,t in enumerate(y)if t))
    for i in (9,11,13):
        print(i,Fraction(y[i],factorial(i)))
    test_selector()
