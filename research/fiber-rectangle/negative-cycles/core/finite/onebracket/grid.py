"""A second computation by insertion on the original Catalan grid."""
from math import comb,factorial
from functools import cache
if not __debug__:
    raise RuntimeError('Tests require assertions enabled.')
Z=(0,)*9
ONE=(1,)+(0,)*8

def mul(a,b):
    return tuple(sum(a[j]*b[i-j] for j in range(i+1)) for i in range(9))
def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))
def add(a,b):
    return tuple(x+y for x,y in zip(a,b))
def scale(c,a):
    return tuple(c*x for x in a)
def y(l):
    return tuple(comb(2*i,i)//(i+1)*l**(i+1) for i in range(9))
def vv(j,z):
    # v(j*lambda)^z where v(t)=(1-4t)^(-1/2)
    a=[1]
    for i in range(1,9):
        x=a[-1]*2*j*(z+2*(i-1))
        assert x%i==0
        a.append(x//i)
    return tuple(a)

@cache
def gap(i,j):
    return sub(y(i),y(j))

@cache
def depth(F):
    if isinstance(F,int):return 1
    return depth(F[0])+depth(F[1])

@cache
def power(t,j):
    if j==0:return ONE
    g=gap(t[1],t[0])
    return mul(g,power(t,j-1))

def insert(P,Q,t):
    n=depth(P)
    acc=Z
    for i in range(depth(Q)):
        c=sub(ev(P,t[i:i+n+1]),ev(P,t[i+1:i+n+2]))
        acc=add(acc,mul(c,ev(Q,t[:i+1]+t[i+n+1:])))
    return acc

@cache
def ev(F,t):
    assert len(t)==depth(F)+1
    if isinstance(F,int):return power(t,F)
    P,Q=F
    m,n=depth(P),depth(Q)
    v=sub(mul(ev(Q,t[:n+1]),ev(P,t[n:])),mul(ev(P,t[:m+1]),ev(Q,t[m:])))
    return add(v,sub(insert(P,Q,t),insert(Q,P,t)))


def value(F):
    r=depth(F)
    z=ev(F,tuple(range(r+1)))
    assert r<=9 and not any(z[:r-1])
    return z[r-1]

def mark(F,s,u):
    # the coefficient of one marked letter, exponent 4s+u
    r=depth(F)
    code=Z
    for slot in range(r):
        a=tuple(j+s*(j>slot) for j in range(r+1))
        code=add(code,mul(ev(F,a),vv(slot,4*s+u)))
    assert code[r-1]%2**(r-1)==0 and not any(code[:r-1])
    return code[r-1]//2**(r-1)

def diff(x,k=1):
    for _ in range(k):
        x=[b-a for a,b in zip(x,x[1:])]
    return x

def check(E,r):
    F=E
    for _ in range(r-1):F=2,F
    L=value(F)
    js=[value((2*j+2,F)) for j in range(-1,r+4)]
    assert js[0]==0
    print('E,r,L,three probes',E,r,L,js[1:4])
    for j,t in enumerate(js,start=-1):
        u=2*j
        J=mark(F,1,u)
        assert t==2*L*((4*r+E-4)*(r+1)**(u+2)+r*(u-2)+4-E)-2**r*(u+2)*J
    # Independent verification on lines s=0,...,5
    if r>=E:
        D=(r-1)*(2**(E+1)-2)-3*E*r+6
        for s in range(6):
            b=[mark(F,s,u) for u in range(r+1)]
            high=diff(b,r-2)
            assert high[0]==high[1]==high[2]
            t=1
            for i in range(1,r+1): t*=(s+i)**2-1
            w=s*(s+r+1)
            for i in range(2,r): w*=s+i
            assert high[0]==factorial(r-2)*factorial(r-1)*((E-2)*t*(r==E)-D*w)
        W=D-(E-2)*factorial(r+1)*(E==r)
        poly=2**(2*r-2)*(r+2)*factorial(r)*factorial(r-1)*W
        X=(r+1)**2
        for z,j in enumerate(diff(js,r-1)):
            assert j==2*(4*r+E-4)*L*X**z*(X-1)**(r-1)+factorial(r-1)*poly
    ev.cache_clear()
    power.cache_clear()
    gap.cache_clear()

if __name__=='__main__':
    for E in (4,6,8,10):
        for r in range(2,9):check(E,r)
    print('Direct grid checks complete.')
