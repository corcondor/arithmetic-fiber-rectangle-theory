"""Rational audit of the local error expansion and individual beta terms.

Run with the parent directory containing check.py. No floating point signs
or finite verification are used by the proof.
"""
from fractions import Fraction as F
from math import comb, factorial, prod
from pathlib import Path
from sys import path
path.insert(0,str(Path(__file__).resolve().parents[1]))
from check import recurrence
if not __debug__:
    raise RuntimeError("Enable assertions.")


def audit(m,d,T):
    s=d+2
    r=m-1
    alpha=F(2,s)
    g={1:F(1)}
    b={1:F(1)}
    B={1:F(1)}
    for M in range(2,m+1):
        g[M]=sum((i-alpha*(M-i))*g[i]*g[M-i]/((M-1)*comb(M-1,i)**d)
                 for i in range(1,M))
        b[M]=b[M-1]*(1-alpha/(M-1))
        B[M]=B[M-1]*(1+F(max(T-2,0),s*(M-1)))
    D=g[m]/b[m]
    N={M:F(M)**max(0,T)/B[M] for M in range(1,m+1)}
    def near(M):
        return B[M-1]*(1+F(T-2,s*(M-1)))/B[M]
    def K(n,M):
        return comb(m-n-1,m-M)*prod(near(h) for h in range(M+1,m+1))
    H={M:(-1)**(M-1)*F(M)**T*g[M]/B[M] for M in range(1,m+1)}
    P=sum((-1)**(j-1)*F(j)**T*b[j]*K(0,j)/B[j] for j in range(1,m+1))
    residual=sum(K(0,j)*H[j]*(1-D*b[j]/g[j]) for j in range(1,m+1))
    for n in range(1,m):
        Hnew={}
        for M in range(n+1,m+1):
            p=M-n-1
            coeff={}
            for i in range(n,M):
                l=M-i
                coeff[i]=((-1)**(l-1)*g[l]*comb(p,l-1)/comb(M-2,l-1)
                          /comb(M-1,l-1)**d*B[i]/B[M]
                          *(s*i+(T-2)*l-(2*i+(T-2)*l)*F(l,M)**d)/(s*(M-1)))
            Hnew[M]=H[M]+sum(u*H[i] for i,u in coeff.items())
            coeff[M-1]-=near(M)
            residual+=K(n,M)*sum(u*H[i] for i,u in coeff.items())
            assert sum(map(abs,coeff.values()))<=2*m*m*F(1,M)**(d//2)
        H=Hnew
    L=recurrence(d+1,d+T+1,m)[-1]
    Z=F(L,(2*s)**r*factorial(r)*factorial(m)**d)/B[m]
    assert H[m]==Z==D*P+residual
    assert abs(residual)<=4*m**4*sum(
        min((3*m)**M,6**m)*N[M]/M**(d//2) for M in range(2,m+1))
    if d>=12*m:
        assert Z*(1 if T<=r else (-1)**r)>0
    if T<=0 or T-(T+s-1)//s>=r:
        return 0
    for k in {0,1,2,T,T+1}:
        c=k-alpha
        direct=sum((-1)**(j-1)*comb(r,j-1)*F(j)**T/(j+c)
                   for j in range(1,m+1))
        poly=sum((-1)**(j-1)*comb(r,j-1)*(-c)**v*j**(T-1-v)
                 for j in range(1,m+1) for v in range(T-r))
        assert direct-poly==factorial(r)*c**T/prod(j+c for j in range(1,m+1))
    if T%s:
        return 1
    # Exact finite beta expansion for the excluded resonance lines
    L=T//s
    rhs=sum((-1)**k*comb(L-1,k)*factorial(r)*(k-alpha)**T/
            prod(j+k-alpha for j in range(1,m+1)) for k in range(L))
    beta=factorial(L-1)/prod(j-alpha for j in range(1,L+1))
    assert P*beta==rhs
    return 2


totals=[0,0,0]
for m in (3,5,9,13,17):
    for d in (2,4,8,12*m):
        s=d+2
        for T in sorted({2-d,-2,2,4,m-1,m+1,s,s+2,2*s,2*s+2}):
            if T and T+d>=2:
                totals[audit(m,d,T)]+=1
print('Exact recurrence, path decomposition and (1):',sum(totals))
print('Individual partial fractions including the quotient:',sum(totals[1:]))
print('Finite beta identities on the exceptional lines:',totals[2])
