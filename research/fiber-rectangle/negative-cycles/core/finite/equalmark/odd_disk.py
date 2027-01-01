"""Finite certificate for the odd-depth second disk. Python 3.10+."""
from math import factorial, prod, comb
from fractions import Fraction
from functools import cache

if not __debug__:
    raise RuntimeError("Run without -O.")

def trim(a):
    while a and not a[-1]:
        a.pop()
    return tuple(a)

def add(*args):
    z=[0]*max(map(len,args))
    for a in args:
        for i,x in enumerate(a):
            z[i]+=x
    return trim(z)

def mul(*args):
    z=(1,)
    for a in args:
        if type(a)==int:
            z=trim([x*a for x in z])
        elif a:
            w=[0]*(len(z)+len(a)-1)
            for i,x in enumerate(z):
                for j,y in enumerate(a):
                    w[i+j]+=x*y
            z=trim(w)
        else:
            return ()
    return z

def red(a):
    return trim([x%32 for x in a])

def exact(a,d):
    z=[]
    for x in a:
        y=Fraction(x,d)
        assert y.denominator%2
        z.append(y.numerator*pow(y.denominator,-1,32)%32)
    return trim(z)

def M(i,j,e):
    return mul((i+j,e),add(mul(2,(i-j,e),(j-i,e*(j-1))),mul(-j,(i,e))))

W=[(),(1,)]
H=[(),(1,)]
for n in range(2,21):
    A=add(*(mul(comb(n-2,i-1),M(i,n-i,0),W[i],W[n-i]) for i in range(1,n)))
    assert all(x%2==0 for x in A)
    W.append(trim([x//2 for x in A]))
    H.append(add(*(mul(comb(n-2,i-1),M(i,n-i,2),H[i],W[n-i]) for i in range(1,n))))

def K(d,l,a,b):
    x=(l,a);y=(d,b)
    return mul(y,add(mul(x,x),mul(2,add(mul(2,x),y),add(mul(d,x),mul(1-l,y)))))

@cache
def jump(N,d,l):
    den=2**((d+l-1)//2-(d-1)//2)*factorial(l-1)
    c=prod(N-d-j for j in range(1,l))
    return (exact(mul(c,W[l],K(d,l,0,0)),den),
            exact(mul(c,H[l],K(d,l,2,0)),den),
            exact(mul(c,W[l],K(d,l,0,2)),den))

def states(N,top):
    a=[()];b=[()]
    for n in range(1,top+1):
        z=[];w=[]
        if n<=20:
            c=prod(N-j for j in range(1,n))
            den=2**((n-1)//2)*factorial(n-1)
            z.append(exact(mul(c,n**4,W[n]),den))
            w.append(exact(mul(c,H[n],*((n,2),)*4),den))
        for l in range(1,min(n,21)):
            d=n-l
            p,q,r=jump(N,d%64,l)
            if p and a[d]: z.append(mul(p,a[d]))
            if q and a[d]: w.append(mul(q,a[d]))
            if r and b[d]: w.append(mul(r,b[d]))
        a.append(red(add(*z)) if z else ())
        b.append(red(add(*w)) if w else ())
        if n%64==N:
            yield n,red(add(mul((1,2),a[n]),b[n]))

def expected(n):
    r=n//2
    if n==3: return 1,0,1,False
    if n==5: return 2,0,0,False
    if r%2: return 1,(r+1)//2,(r-1)//2,False
    if r%4==0: return 2,r//2+1,r//2-1,False
    if r%8==6: return 3,r//2+1,r//2+2,False
    return 3,r//2+2,r//2-1,True

def check():
    count=0
    for N in range(1,64,2):
        for n,p in states(N,479):
            if n<3: continue
            h,i,j,extra=expected(n)
            scale=2**(h+1)
            expect=mul((1,1,1) if extra else (1,),(0,)*i+(1,),
                       tuple(comb(j,l) for l in range(j+1)),((n+1)//2,1))
            f=trim([x%2 for x in expect])
            assert all(x%scale==0 for x in p)
            g=trim([(x//scale)%2 for x in p])
            assert f==g
            count+=1
    assert count==239
    print("PASS",count,"odd initial identities at depths 3..479")
if __name__=='__main__':
    check()
