"""Small integer bounds for all-depths.md. Python 3.10+, assertions enabled."""
from fractions import Fraction as F
from math import comb, isqrt
if not __debug__:
    raise RuntimeError("Enable assertions.")
def coeff(m,M):
    return 6*M*M*3**M*comb(m,M-1)
def J(M):
    return max(2,M-1)
def rhs(m,d,t):
    return sum(F(coeff(m,j)*j**t,J(j)**d) for j in range(2,m+1))

for m in range(2,81):
    d=max(m,34)
    assert 200*5**(m-1)*rhs(m,d,m-1)<m**(m-1),m
print('Large T, m = 2..80, all d >= max(m,34)')

for d in range(34,200):
    for q in range(6,2*(2*d-1).bit_length()+1,2):
        A=sum(F((-1)**(j-1)*comb(d-1,j-1),j**(q-1)) for j in range(1,d+1))
        assert A>=F(q+2,d+2)+F(1,5*d),(d,q)
    assert 10*d*d*rhs(d,d,0)<1,d
print('Negative T, d = 34..199')

for d in range(70,90):
    for T in range(2,d,2):
        assert 16*d*(d+2)**2*comb(d+T,T)*rhs(d,d,T)<T**T,(d,T)
print('Small positive T, d = 70..89')

lo=90
bins=0
while lo<36000:
    hi=lo if lo<150 else lo+lo//10
    n=min(hi,2999)
    # Integer majorant on lo<=d<=hi inclusive, with n-1 summands.
    scale=16*hi*(hi+2)**2
    b=hi
    h=9
    den=1
    for j in range(2,n+1):
        numer=scale*6*j*j*h*b
        exponent=(isqrt(25*hi*j)+2)//2
        if lo<150:
            den+=((numer<<exponent)<<40)//(J(j)**lo)+1
        else:
            assert (n*numer).bit_length()+exponent <= lo*(J(j).bit_length()-1),(lo,hi,j)
        b=b*(hi-j+1)//j
        h*=3
    assert den<1<<40,(lo,hi)
    bins+=1
    lo=hi+1
print('Uniform bounds, d = 90..35999, blocks:',bins)
