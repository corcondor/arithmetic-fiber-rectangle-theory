"""Independent path intervals for nonconstant padding and multiple copies."""
from functools import lru_cache
from itertools import product
from collections import Counter
from math import prod, factorial
from fractions import Fraction as Q
if not __debug__: raise RuntimeError("enable assertions")
B=1<<224

@lru_cache(None)
def average(q):
    c=Counter(q)
    n=len(q)
    values=tuple(sorted(c))
    @lru_cache(None)
    def f(m):
        t=sum(m)
        if t==0:return B,B
        L=U=0
        for j,a in enumerate(m):
            if a:
                l,u=f(m[:j]+(a-1,)+m[j+1:])
                L+=a*l
                U+=a*u
        d=t
        if t<n:
            cost=t*(n-t)
            d*=cost+sum(x*y for x,y in zip(m,values))
            L*=cost
            U*=cost
        assert d>0
        return L//d,-((-U)//d)
    ans=f(tuple(c[x] for x in values))
    f.cache_clear()
    return ans

def check(h,k,odd,all_rows):
    s=(1,)*(h//2)+(-1,)*(h//2)
    cols=list(product((-1,1),repeat=h))
    pad=[tuple(x*(1 if i in I else -1) for i,x in enumerate(s))
         for I in (range(h),(0,),(1,),range(2,h))]+[(-1,)*h]*odd
    T=[[w for w in cols if prod(w)==e]*k+pad for e in (1,-1)]
    N=len(T[0])
    for M in T:
        assert all(sum(r)==-odd for r in zip(*M))
    rows=[x for x in cols if sum(x)==0] if all_rows else [s]
    lower=[]
    for x in rows:
        ((a,b),(c,d))=[average(tuple(sorted(sum(y*z for y,z in zip(x,w)) for w in M))) for M in T]
        v=a-d if h%4==0 else c-b
        C=Q(v*N**h,B*k*2**h*factorial(h-1))
        assert C>Q(1,4)
        lower.append(C)
    print("h k N states",h,k,N,len(rows),"min normalized lower floor x 10^12",
          (min(lower)*10**12)//1)
for h,k in [(4,2),(4,3),(6,2)]:
    for odd in (0,1):check(h,k,odd,h==4)
