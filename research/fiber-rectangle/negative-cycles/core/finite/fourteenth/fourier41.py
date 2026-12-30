"""Hecke normalization and sign-twist checks. Python 3.10+, no packages."""
from pathlib import Path
import sys
from fields41 import chi, primes

base = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(base/'thirteenth'))
from trace import centered, kernel, lie, packed, pull, series, trace, U_series
from math import lcm


def invert(a, modulus):
    assert a[0] == 1
    v = [1]
    while len(v) < len(a):
        n = min(2*len(v), len(a))
        t = packed(a[:n], v, modulus, n-1)
        t = [(-z)%modulus for z in t]
        t[0] = (2+t[0])%modulus
        v = packed(t, v, modulus, n-1)
    return v


def eisenstein(n,m):
    a = [1]+[0]*n
    b = [1]+[0]*n
    for i in range(1,n+1):
        c,d = 240*i**3 % m, -504*i**5 % m
        for j in range(i,n+1,i):
            a[j] = (a[j]+c)%m
            b[j] = (b[j]+d)%m
    square = packed(a,a,m,n)
    v = packed(square,invert(b,m),m,n)
    assert packed(v,b,m,n) == square
    return v


def transform(v,n):
    return 3503*v[n]-6*(v[2*n]+(0 if n%2 else 2*v[n//2]))


def square():
    p = 41
    m = p**4
    bound = 3 if sys.argv[1:] else 2
    v = eisenstein(2*p**bound,m)
    assert v[1] == 984 and v[2] == 574488
    assert v[41] % 41**3 == 52398
    print('a, v_(41^a), transformed coefficient, trace tau_a (mod 41^4)')
    for a in range(bound+1):
        n = p**a
        t = transform(v,n)*pow(24,-1,m)%m
        assert t%p == 1
        tau = None
        if a:
            assert v[n] % (p*p) == 287
            tau = (v[n]-2*v[n//p]+(v[n//p**2] if a>=2 else 0))*pow(2,-1,m)%m
            assert tau % p**(a-1) == 0
            if a == 1: assert tau % p**3 == 15*p*p
            if a == 2: assert tau % p**2 == (-12*p)%p**2
        print(a, v[n], t, tau)


def hecke():
    n = 300
    J,V,_ = series(2*n+10)
    Vstar = [None]
    for k in range(1,n+1):
        t = transform(V,k)
        assert t%24 == 0
        Vstar.append(t//24)
    assert Vstar[1] == 1
    count = 0
    for p in primes(n):
        for k in range(p,n+1,p):
            s = p
            while k%(s*p) == 0:
                s *= p
            assert (V[k]-V[k//p])%(24*s) == 0
            assert (Vstar[k]-Vstar[k//p])%s == 0
            count += 1
    print('Dold congruences through index', n, 'comparisons', count)
    checks = 0
    for r,L,_ in lie(6):
        if r<5: continue
        R = trace(centered(r))
        d = len(R)-1
        den = lcm(*(c.denominator for c in R))
        scale = den*lcm(*range(1,d+1))
        # For positive m, [q^m] V j^i = [q^(m+i)] V (qj)^i.
        size = 2*n+d
        t = V[:size+1]
        H = [0]*(2*n+1)
        for i,c in enumerate(R):
            assert (c*scale).denominator == 1
            u = int(c*scale)
            for k in range(1,2*n+1):
                H[k] += u*t[k+i]
            t = [sum(z*w for z,w in zip(t[:k+1],J[k::-1])) for k in range(size+1)]
        for p in primes(n):
            s = p
            while s <= n:
                assert Vstar[s]%p == 1
                assert (transform(H,s)-24*L*scale*Vstar[s])%s == 0
                checks += 1
                s *= p
    print('transformed H and V checks, r=5,6:',checks)


def twist():
    ps = [p for p in primes(211 if sys.argv[1:] else 43) if p>=5 and chi(p)]
    length = 2*ps[-1]
    _,V,x = series(length)
    K,_ = kernel(length)
    for p in ps:
        u,_ = U_series(1,K[:2*p+1],p)
        g = pull(V,x,u,p)
        d1,d2 = (u[p]-u[1])%p, (u[2*p]-u[2])%p
        assert g[1:3] == [1,1961%p]
        diff = tuple(((1-chi(k*p))*g[k*p]//2-g[k])%p for k in (1,2))
        if chi(p) == -1:
            assert diff == (d1,(d2+1968*d1)%p)
        else:
            assert diff == (p-1,(-1961)%p)
        assert (diff==(0,0)) == (chi(p)==-1 and d1==d2==0)
        if p in (7,11,41):print('p, chi, two discrepancies, two twisted differences:',p,chi(p),d1,d2,*diff)
    print('weight-two sign-twist comparisons',len(ps))


if __name__ == '__main__':
    if not __debug__ or sys.argv[1:] not in ([],['full']):
        raise SystemExit('Run python3 -B fourier41.py [full] without -O')
    square()
    hecke()
    twist()
