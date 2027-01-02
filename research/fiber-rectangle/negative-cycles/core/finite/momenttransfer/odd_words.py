"""Odd convergent words and the two-contraction diagonal.
Python 3.10+, standard library. The five k-values prove a degree-four identity.
Checks using the cut and grid at individual depths are supplementary.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb, factorial, prod

if not __debug__:
    raise RuntimeError("Run without -O.")

def second(k):
    # Degree 2 of a monic quartic. Its four linear terms come from
    # the two rising, two falling, and final factors, after dividing by z.
    answer = 0
    for i,j,l,t in product(range(k),repeat=4):
        sigma=Counter()
        for u,v in ((i,j),(l,t)):
            if u>v:
                sigma[u]+=1
                sigma[v]-=1
        shifts = [int(i==l),-int(j==t)] + list(sigma.values())
        # extra zero factors have no effect on this elementary symmetric sum
        answer += (sum(shifts)**2-sum(x*x for x in shifts))//2
    return answer

def c(k):
    return -F(k*k*(k*k-k+1),2)

def test_identity():
    for k in range(5):
        val=second(k)
        assert c(k)==F(k*(k*k-1),6)+F(val,2)
        print("k", k, "raw two-contraction sum",val, "diagonal", c(k))

@cache
def cut(w,rs):
    if not rs:
        return int(not w)
    k=rs[0]
    p='0'+w+'1'
    total=0
    for i in range(len(w)-k+1):
        block=w[i:i+k]
        if block.count('1')!=1:
            continue
        a=block.index('1')
        total+=(int(p[i+k+1])-int(p[i]))*(-1)**a*comb(k-1,a)*cut(w[:i]+w[i+k:],rs[1:])
    return total

def lam(m,i):
    w='100'*(i-1)+'10000'+'100'*(m-i)
    return sum((-1)**j*comb(m-1,j)*cut(w,(3,)*(m-1-j)+(5,)+(3,)*j) for j in range(m))

def odd(m):
    def mul(a,b):
        return [sum(a[j]*b[n-j] for j in range(n+1)) for n in range(m+1)]
    v=[1]+[0]*m
    t=[0]*(m+1)
    for i in range(1,m+1):
        A=[i]
        for n in range(1,m+1):
            A.append(sum(A[j]*A[n-1-j] for j in range(n))-(m+1)*A[n-1])
        sq=mul(A,A)
        v=mul(v,sq)
        l=lam(m,i)
        assert l==5*(-1)**i*comb(m-1,i-1)
        t=[a+l*b for a,b in zip(t,sq)]
    return mul(v,t)

def closed(m):
    if m==2:
        return -750
    p=2*m**5+9*m**4+24*m**3-36*m*m+10*m+3
    cat=comb(2*m-4,m-2)//(m-1)
    return 5*(-1)**m*factorial(m)**2*factorial(m-1)*cat*F((m+1)*p,6)

def check():
    for m in range(2,11):
        f=odd(m)
        assert not any(f[:max(m-3,0)])
        s=f[m]+c(m+1)*f[m-2]
        assert s==closed(m) and f[m-2]!=0
        print("m",m,"grid[m-2]",f[m-2],"grid[m]",f[m],"Dodd",s,"Codd",s*F(2*factorial(m),m+1))

if __name__=='__main__':
    test_identity()
    check()
