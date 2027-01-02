"""Cross-check the polynomial recursion by summing all binary words.
Only standard-library integer arithmetic. All indices decrease.
"""
from math import comb
from itertools import combinations
from projection import deriv, cut
from higher import witness


def direct(r, t, b):
    # Direct coefficient evaluation of the cut polynomial at the roots.
    # Use a power series for (1-sqrt((1+kx)^2-4ix))/(2x).
    k=r+1
    w=t*(r-1)+b

    def mul(f,g):
        return [sum(f[j]*g[n-j] for j in range(n+1)) for n in range(k)]
    powers=[]
    for i in range(r,0,-1):
        root=[1,k-2*i]
        for n in range(2,r+2):
            num=(k*k if n==2 else 0)-sum(root[j]*root[n-j] for j in range(1,n))
            assert num%2==0
            root.append(num//2)
        grid=[i]+[-v//2 for v in root[2:]]
        assert all(v%2==0 for v in root[2:])
        powers.append([[1]+[0]*r])
        for n in range(w-r):
            powers[-1].append(mul(powers[-1][-1],grid))
    ans=[0]*k
    words=0
    for hits in combinations(range(1,w),r-1):
        words+=1
        parts=tuple(v-u for u,v in zip((0,)+hits,hits+(w,)))
        d=sum((-1)**j*comb(r-1,j)*deriv(parts,(t,)*(r-1-j)+(b,)+(t,)*j)
              for j in range(r))
        if d:
            f=[d]+[0]*r
            for p,P in zip(parts,powers):
                f=mul(f,P[p-1])
            ans=[u+v for u,v in zip(ans,f)]
    assert tuple(ans)==witness(r,t,b)[0]
    cut.cache_clear()
    print('r,t,b =',r,t,b,'weight',w,'words',words,'grid',ans,'PASS')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    for r in range(2,6):
        direct(r,3,5)
        direct(r,3,7)
    direct(3,5,3)

