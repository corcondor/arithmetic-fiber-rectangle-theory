"""Exact integer recurrence for the repeated Lie bracket at depth r.
A separate check at depths 2..10. No assumption of free Lie generators.
"""
from math import comb, factorial
from fractions import Fraction
from functools import cache

def witness(r,a=3,b=5):
    k=r+1
    def mul(f,g):
        return tuple(sum(f[i]*g[n-i] for i in range(n+1)) for n in range(k))
    def total(arr):
        return tuple(sum(col) for col in zip(*arr))
    @cache
    def grid(i):
        # A_i+x A_i(k-A_i)=i
        v=[i]
        for n in range(1,k):
            v.append(-k*v[n-1]+sum(v[j]*v[n-1-j] for j in range(n)))
        return tuple(v)
    @cache
    def gap(i,j,t):
        f=tuple(a-b for a,b in zip(grid(i),grid(j)))
        val=f
        for _ in range(t-2):val=mul(val,f)
        return val
    @cache
    def evaluate(indices,pos):
        # pos marks the location of the single b among all a cuts (0 based).
        if not indices:return (1,)+(0,)*r
        degree=a if pos else b
        sub=[evaluate(indices[:j]+indices[j+1:],pos-1) for j in range(len(indices))]
        ans=[mul(gap(indices[-1],0,degree),sub[-1])]
        for j,(i,l) in enumerate(zip(indices,indices[1:])):
            ans.append(mul(gap(i,l,degree),tuple(x-y for x,y in zip(sub[j],sub[j+1]))))
        return total(ans)
    ind=tuple(range(r,0,-1))
    poly=total([tuple((-1)**j*comb(r-1,j)*v for v in evaluate(ind,r-1-j))
                for j in range(r)])
    # Outer pivots applied to P at -x and x
    f=tuple(((-1)**j+(-1)**r)*val for j,val in enumerate(poly))
    # Coefficients from histories leaving the longest interval [0,r] to the end.
    @cache
    def keep(lo,hi):
        if hi-lo==1:return (1,)+(0,)*r
        terms=[]
        for i in range(lo+1,hi):
            v=tuple(x-y for x,y in zip(gap(i,lo,3),gap(hi,i,3)))
            u=mul(v,mul(keep(lo,i),keep(i,hi)))
            terms.append(tuple(comb(hi-lo-2,i-lo-1)*n for n in u))
        return total(terms)
    assert keep(0,r)==(0,)*(r-1)+(leading(r),-4*(r-1)*leading(r))
    return poly,f

@cache
def leading(n):
    if n==1:return 1
    return -2*n*sum(comb(n-2,i-1)*leading(i)*leading(n-i)*
                    (i*(n-i)+2*(2*i-n)**2) for i in range(1,n))

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Run without -O")
    for a,b in [(3,5),(3,7),(5,3)]:
        print("depth 3",a,b,witness(3,a,b)[0])
    print("depth r; h=4r+2; weight=3r+2; b=5")
    for r in range(2,11):
        p,f=witness(r)
        assert not any(f[:-1]) and f[-1]
        print(r,4*r+2,3*r+2,'G leading',leading(r),'grid',p,'outer pivots',f[-1])
        print('cut functional on the single-power coefficient',Fraction((-1)**r*factorial(r),r+1)*f[-1])

