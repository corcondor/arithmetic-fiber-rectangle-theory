"""A one-digit gain over the p-adic row test and a new 11-adic family.
The recurrence functions v and c adapt ../rectangleperiods/rows/odd.py.
All arithmetic is integral. The larger samples check just the Lucas step.
"""
from math import comb, factorial
from functools import lru_cache
from collections import Counter

if not __debug__:
    raise RuntimeError('enable assertions')


@lru_cache(None)
def Q(j):
    if not j:
        return (1,)
    q = [0]*(2*j+1)
    for i,a in enumerate(Q(j-1)):
        q[i+1] += (1-i)*a
        q[i+2] += i*a
    return tuple(q)


def luc(N,n,p):
    x = 1
    while n:
        x = x*comb(N%p,n%p)%p
        N,n = N//p,n//p
    return x


def polynomial(p,A,B,m):
    n = m-1
    k,z = divmod(2*A,p-1)
    assert not z
    t,j = divmod(2*B,p-1)
    rho = (A+1)*n+B
    assert m<=p**(v(rho,p)+1)
    shift = int(m%p==0)
    h = (p*k+1)*n+p*t-1-shift
    return (1-shift*rho)*pow(-A,n-shift,p)*sum(
        a*luc(h+i,n-shift,p) for i,a in enumerate(Q(j)) if a)%p


def v(x, p):
    assert x > 0
    j = 0
    while x % p == 0:
        x //= p
        j += 1
    return j


def c(A, B, m, p):
    f = factorial(m-1)
    u = p**v(f, p)
    mod = p*u
    C, E = A+1, B-A-1
    g = [0, 1]
    binom = [[comb(i,j)%mod for j in range(i+1)] for i in range(m)]
    powers = [pow(i, 2*A, mod) for i in range(m+1)]
    for n in range(2, m+1):
        g.append(sum(binom[n-2][i-1]*powers[i]*(n-i-C*i)*g[i]*g[n-i]
                     for i in range(1, n)) % mod)
    h = [pow(i, 2*B, mod)*g[i] % mod for i in range(1, m+1)]
    for r in range(1, m):
        out = h[1:]
        for n in range(len(out)):
            z = r+n+1
            for j in range(n+1):
                i, l = r+j, n-j+1
                K = (C*i+E*l)*powers[z]-(i+E*l)*powers[l]
                out[n] += binom[n][j]*K*h[j]*g[l]
            out[n] %= mod
        h = out
    assert h[0] % u == 0
    return h[0]//u * pow(f//u, -1, p) % p


def product_formula(p,A,B,m):
    n = m-1
    k = 2*A//(p-1)
    q,r = divmod(2*B-1,p-1)
    M,j = divmod(m,p)
    if not j:
        return 0
    # second-kind Stirling number S(j+r,j)
    S = [1]+[0]*j
    for i in range(j+r):
        S = [0]+[(S[v-1]+v*S[v])%p for v in range(1,j+1)]
    return pow(-A,n,p)*S[j]*luc(k*n+M+q,M,p)%p


def predict(p,A,B,m):
    a = product_formula(p,A,B,m)
    assert a==polynomial(p,A,B,m)
    return a


def grid():
    ct = Counter()
    for p in (3,5,7,11,13,17,19):
        for k in range(1,6):
            A = k*(p-1)//2
            for B in range(1,2*p+3):
                for m in range(2,24):
                    j = v((A+1)*(m-1)+B,p)
                    if m>p**(j+1):
                        continue
                    a,b = predict(p,A,B,m),c(A,B,m,p)
                    assert a==b,(p,A,B,m,a,b)
                    ct['total'] += 1
                    ct['extra'] += int(m>p**j)
                    ct['units'] += int(a!=0)
                    ct['multiple units'] += int(m%p==0 and a!=0)
                    ct['extended units'] += int(m>p**j and a!=0)
                    ct['extended units above p'] += int(m>p**max(1,j) and a!=0)
                    ct['new terminal units'] += int(2*B%(p-1)!=2%(p-1) and a!=0)
    print(dict(ct))


def branches():
    valid = direct = 0
    for u in (1,2,3,4,6,7,8,20,49,142,399,600):
        s,bit = divmod(u,2)
        P = 11**u
        r = 1+2*bit
        for w in range(11):
            A,B = 15+40*w,2+5*w
            for l in range(11):
                n = (r*P-1)//8+l*P
                a = predict(11,A,B,n+1)
                rhs = (pow(-A,n,11)*5*pow(2,s,11)*pow(4,s+bit-1,11)*comb(l+4*r,l))%11
                assert a==rhs,(u,w,l,a,rhs)
                assert (a!=0)==(w!=1 and l<=6+3*bit)
                valid += 1
                if w==l==0:
                    print("u",u,"digits in depth",len(str(n+1)),"c mod 11",a)
                if n<20 or (u,w,l) in ((2,0,1),(2,1,1),(2,2,1),(2,0,2),(1,0,9),(1,0,10)):
                    assert a==c(A,B,n+1,11)
                    direct += 1
    print(valid,"Lucas tests,",direct,"direct recurrences, PASS")


def beyond():
    # The simpler evaluation may fail one digit further.
    for p,m,A,B in ((3,4,1,2),(3,10,1,3),(5,6,2,1),(5,26,2,5),
                    (7,8,3,1),(7,50,3,7),(11,12,5,1)):
        assert m==p**(v((A+1)*(m-1)+B,p)+1)+1
        a,b = product_formula(p,A,B,m), c(A,B,m,p)
        assert a!=b
        print("beyond: p m a b",p,m,2*A+1,2*B+1,"formula",a,"actual",b)


if __name__=='__main__':
    grid()
    branches()
    beyond()
