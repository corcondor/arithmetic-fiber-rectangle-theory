"""Exact checks for return.md and the principal sum of region.md."""
from pathlib import Path
import sys
from math import comb, factorial, prod
from fractions import Fraction as F
from sympy import Matrix
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from check import recurrence

if not __debug__:
    raise RuntimeError("Enable assertions.")

def v(x):
    assert x
    x = F(x)
    return ((x.numerator & -x.numerator).bit_length()
            - (x.denominator & -x.denominator).bit_length())

def nodes(m):
    ell = (2*m-1).bit_length()
    D = 1 << max(0, m.bit_length()-3)
    k = 2*m*ell
    k += (-m-k) % D
    p = m*(m+1)//2-2
    return [2+2*(k+i*D) for i in range(p)]

def lower(m):
    return 2*(nodes(m)[0]-2)*((m-2).bit_length()-1)-m//2+v(m)

def S(m,n):
    return recurrence(3,2*n+1,m)[-1]

for m in (2,3,4,5,9):
    z = nodes(m)
    def row(n):
        return [n**i*j**(2*n) for j in range(1,m+1) for i in range(m-j+1)]
    mat = Matrix([row(n) for n in [0,1]+z])
    vnum,den=mat.T.to_DM().solve_den(Matrix(row(2)).to_DM())
    w = [F(int(i),int(den)) for i in vnum.to_Matrix()][2:]
    assert all((-1)**i*y>0 for i,y in enumerate(w))
    data = [S(m,n) for n in z]
    assert all(x*(-1)**(m-1)>0 and v(x)==3*(m-1)-v(m) for x in data)
    terms = [x*y for x,y in zip(data,w)]
    assert sum(terms)==S(m,2)
    val = [v(x) for x in terms]
    loss = v(S(m,2))-min(val)
    if m==9: assert loss==916 and min(val)==-890
    if m>=4:
        assert loss>=lower(m)
        assert val.count(min(val))%2==0
        assert min(map(v,w))<=-2*(z[0]-2)*((m-2).bit_length()-1)
    print('m, first node, number of weights, cancellation digits:',m,z[0],len(z),loss)
assert lower(4)==96 and lower(9)==724
u=S(9,2)
assert u==-934900909442334720000 and v(u)==26 and u%(180*4**8)==0
assert nodes(9)[0]==184
for n in range(2,nodes(9)[-1]+1):
    x=S(9,n)
    correction=u*comb(n,2)*4**(n-2)
    y=x-correction
    assert v(correction)>=26 and correction%(180*4**8)==0
    if n==2: assert y==0
    if (32+2*n)%8==0: assert v(x)==v(y)==24
    if n>=181: assert y>x>0
    D=16+2*n
    assert 10*(1+D-3)==(D-2)*(8+1+1)
print('m=9: S_2, valuation, lower bound:',u,v(u),lower(9))
cases=0
for m in range(2,10):
    ell=(2*m-1).bit_length()
    r=m-1
    d=32*m*ell
    s=d+2
    for T in sorted({2-d,-d//2,-2,2,4,2*m,8*m*ell-2}):
        def G(j):
            return (prod(F(s*i-2,s*i) for i in range(1,j))
                    *prod(F(s*i+T-2,s*i) for i in range(j,m)))
        P=sum((-1)**(j-1)*comb(r,j-1)*F(j)**T*G(j) for j in range(1,m+1))
        L=recurrence(d+1,d+1+T,m)[-1]
        exact=F(L,(2*s)**r*factorial(r)*factorial(m)**d)
        err=F(16*m*m*4**m*m**max(T,0),2**d)
        bound=F(m**T,8*s*2**(T+m)*(2*m)**(2*m)) if T>0 else F(1,m*s)
        assert abs(exact-P)<=err<bound<=abs(P)
        assert exact*(1 if T<=r else (-1)**r)>0
        cases+=1
print('Exact principal-sum and error checks:',cases)
