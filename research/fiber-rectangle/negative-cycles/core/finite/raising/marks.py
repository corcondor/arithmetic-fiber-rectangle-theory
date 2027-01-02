"""First-visible variation of the depth-eight ordinary word. Computation modulo x^10."""
from itertools import permutations
from functools import cache
from math import comb
if not __debug__:raise RuntimeError('Enable asserts.')
from words import outer
a=outer(7)
def mul(x,y):
    return tuple(sum(x[j]*y[i-j]for j in range(i+1))for i in range(10))
def sub(x,y):return tuple(u-v for u,v in zip(x,y))
def add(x,y):return tuple(u+v for u,v in zip(x,y))
@cache
def gap(k,n):return tuple(comb(2*i,i)//(i+1)*((k+n)**(i+1)-k**(i+1)) for i in range(10))
@cache
def vv(k,z):
    a=[1]
    for i in range(1,10):
        t=a[-1]*2*k*(z+2*i-2)
        assert t%i==0
        a.append(t//i)
    return tuple(a)
@cache
def van(arr):
    if not arr:return (1,)+(0,)*9
    x=van(arr[:-1])
    for q in arr[:-1]:
        x=mul(x,sub(arr[-1],q))
        if not any(x):break
    return x
@cache
def power(x):
    y=mul(x,x)
    return mul(mul(y,y),mul(y,x))
def mark(seq):
    x=0; X=[];u=(1,)+(0,)*9
    for n,d in seq:
        if (n,d)!=(1,0):u=mul(u,vv(x,4*n-4+d))
        X.append(gap(x,n))
        x+=n
    w=(0,)*10
    X=tuple(X)
    for i,c in enumerate(a):
        z=mul(power(X[i]),van(X[:i]+X[i+1:]))
        w=add(w,tuple(c*r for r in z))
    return mul(w,u)
def mixed(x):
    w=(0,)*10
    for a0 in set(permutations(x+((1,0),)*(8-len(x)))):
        w=add(w,mark(a0))
    if w[-1]:print(x,w,flush=True)
    assert not any(w[:9])
    return w[-1]
if __name__=='__main__':
    z=mixed(((2,2),(3,2),(4,2)))
    assert z==115221547450368
    checks=[]
    for u in (2,4):
        for i in (2,3,4):
            for v in (2,4):
                checks.append(mixed(((i,u),(5,v))))
    assert not any(checks)
    raw=2**6*(-4)*144*(-5184)*z
    assert raw==22019180617090537095168
    print('after three probes, at 15',raw)
