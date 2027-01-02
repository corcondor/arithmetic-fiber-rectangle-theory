"""Frozen CM period, prime table comparison, rational and modular checks."""
from fractions import Fraction as F
from math import comb, isqrt, factorial
from collections import Counter
from pathlib import Path


def H(k):
    return comb(6*k,3*k)*comb(3*k,k)


def coeffs():
    # Lagrange series and the square via the quadratic change 4z(1-z).
    def binom(a,b):
        v=F(1)
        for j in range(b):
            v=v*(a-j)/(j+1)
        return v
    c=[F(H(k),432**k) for k in range(65)]
    sq=[F(H(k)*comb(2*k,k),1728**k) for k in range(65)]
    for k in range(65):
        assert c[k]==binom(-F(2*k+1,2),2*k)*F(1,27)**k*comb(2*k,k)
        assert sum(c[j]*c[k-j] for j in range(k+1))==sum(
            sq[j]*4**j*(-1)**(k-j)*comb(j,k-j) for j in range((k+1)//2,k+1))
        assert sq[k]*1728**k==F(factorial(6*k),factorial(3*k)*factorial(k)**3)
    print("two series identities through degree 64")


def atan(d,n=84):
    assert n%2==0
    l=sum(F((-1)**i,(2*i+1)*d**(2*i+1)) for i in range(n))
    return l,l+F(1,(2*n+1)*d**(2*n+1))


def period():
    a,b=atan(5)
    c,d=atan(239)
    lo,hi=16*a-4*d,16*b-4*c
    v=10**110
    u=isqrt(2*v*v)
    n=340
    T=sum(F(H(i),864**i) for i in range(n))
    L=lo*F(u,v)*T
    U=hi*F(u+1,v)*(T+2*F(H(n),864**n))
    assert L<U and U-L<F(1,10**97)
    q=10**90
    l,h=int(L*q),int(U*q)+1
    assert l+1==h
    def dec(x):
        return str(x//q)+'.'+str(x%q).zfill(90)
    print("period in",dec(l),dec(h))


def data():
    table={}
    for name in ['sixth/spectrum.txt','seventh/primes.txt','eighth/primes.txt']:
        for line in Path('..',name).read_text().splitlines():
            L,R=line.split('|')
            p,g,d,h,*u=map(int,L.split())
            w=list(map(int,R.split()))
            assert p not in table
            table[p]=len(set(u+w))
    assert list(table)==[p for p in range(5,10001) if all(p%j for j in range(2,isqrt(p)+1))]
    return table


def trial(p):
    # Recurrence for H(k)/864^k in Z/(p^2), including terms past degree floor(p/6).
    m=(p-1)//2
    q=p*p
    inv=[0,1]
    for i in range(2,p):
        inv.append(-(q//i)*inv[q%i]%q)
    f=pow(72,-1,q)
    term=val=1
    slope=0
    for i in range(1,p):
        term=term*(6*i-5)*(6*i-1)*f*inv[i]**2%q
        val+=term
        slope+=term*i
    val%=q
    slope%=q
    if p%4==1:
        assert slope==0 and val%p!=0
    else:
        assert val==0 and slope%p!=0
    # Direct point count with the twist and coordinates of the frozen system.
    chi=[-1]*p
    chi[0]=0
    for i in range(1,m+1):
        chi[i*i%p]=1
    fac=-pow(3,-1,p)
    trace=-sum(chi[(fac*(1-6*a*a+4*a*a*a))%p] for a in range(p))
    assert trace%p==pow(-2,m,p)*val%p
    assert (trace==0)==(p%4==3)
    return val,slope,trace


def main():
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    coeffs()
    period()
    e=data()
    print("p  period_mod_p^2  Euler_derivative_mod_p^2  trace  E_p")
    for p in e:
        v,d,t=trial(p)
        if p<=43 or p in (59,61,127,131,9973):
            print(p,v,d,t,e[p])
    print("trace, Hasse, and Sun congruences checked",len(e))
    for a in (1,3):
        counts=Counter(v for p,v in e.items() if p%4==a)
        print("mod 4",a,"primes",sum(counts.values()),"good",counts[0],
              "histogram",sorted(counts.items()))
    assert sum(v==0 for v in e.values())==151


if __name__=='__main__':
    main()
