"""Rational checks for linear.md. Run under specialization/ alongside region.md."""
from fractions import Fraction as Q
from pathlib import Path
from math import comb, prod, factorial
import sys

root = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(root),str(root/'src')]
from check import recurrence

if not __debug__:
    raise RuntimeError("Enable assertions.")

tally=[0,0,0]
tails=0
for m in range(2,13):
    r=m-1
    d=12*m
    s=d+2
    for T in sorted({2-d,-d//2,-2,2,4,m-m%2,2*m,s-2,s,s+2,4*s,4*s+2}):
        b=lambda j:prod(Q(s*i-2,s*i) for i in range(1,j))
        B=lambda j:prod(Q(s*i+max(T-2,0),s*i) for i in range(1,j))
        G=lambda j:Q(b(j))/B(j)*prod(Q(s*i+(T-2),s*i) for i in range(j,m) if T<0)
        P=sum((-1)**(j-1)*comb(r,j-1)*Q(j)**T*G(j) for j in range(1,m+1))
        N=Q(m)**max(0,T)/B(m)
        L=recurrence(d+1,d+T+1,m)[-1]
        exact=Q(L,(2*s)**r*factorial(r)*factorial(m)**d)/B(m)
        err=3*m**3*3**m*N/(2**d)
        if T<0:
            bound=Q(1,m*s)
            tally[0]+=1
        elif T<=r:
            bound=N/(8*m*m*s*24**r)
            tally[1]+=1
        else:
            bound=N/(2*144**r)
            tally[2]+=1
        assert abs(P-exact)<=err<bound<=abs(P), (m,T,float(abs(P-exact)/err),float(err/bound),float(bound/abs(P)))
        assert exact*(1 if T<=r else (-1)**r)>0
    # ceil(log_2(4m)) > ln(4m) and all T tested below are even.
    T=2*m*(4*m-1).bit_length()
    for d in (2,4,8,12*m-2):
        assert (-1)**r*recurrence(d+1,d+1+T,m)[-1]>0
        tails+=1
print('Branches T<0, 0<T<=r, T>r:',tally,'total',sum(tally))
print('Large terminal weight:',tails)
