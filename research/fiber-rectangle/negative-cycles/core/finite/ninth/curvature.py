"""Run with python3 -B curvature.py. Integer arithmetic and the standard library."""
from math import comb, isqrt


def primes(n):
    return [q for q in range(5, n+1) if all(q % i for i in range(2, isqrt(q)+1))]


# Sparse polynomials have exponent triples in (u,r,v) or (s,a,b).
def add(*polys):
    out = {}
    for f in polys:
        for m,c in f.items():
            out[m] = (out.get(m,0)+c) % p
    return {m:c for m,c in out.items() if c}


def scale(f,n):
    return {m:c*n % p for m,c in f.items() if c*n % p}


def mul(f,g):
    out = {}
    for (i,j,k),c in f.items():
        for (x,y,z),d in g.items():
            key = (i+x,j+y,k+z)
            out[key] = (out.get(key,0) + c*d) % p
    return {m:c for m,c in out.items() if c}


def diff(f,n):
    out = {}
    for m,c in f.items():
        if m[n]*c % p:
            out[m[:n]+(m[n]-1,)+m[n+1:]] = m[n]*c % p
    return out


def iterate(f,n):
    for _ in range(n):
        f = add(diff(f,0),mul(v,diff(f,1)),mul(force,diff(f,2)))
    return f


def rescale(f,d):
    assert all(j+k-i>=d for i,j,k in f)
    return {(j+k-i-d,j,k):c for (i,j,k),c in f.items()}


def at_zero(f):
    return {m:c for m,c in f.items() if not m[0]}


def power(f,n):
    z = one
    for _ in range(n):
        z = mul(z,f)
    return z


def legendre_and_primitive(ell):
    # P_ell(1+6h) via the three-term recurrence in the variable A.
    A = add(one,scale(h,6))
    prev,cur = {},one
    for k in range(ell):
        prev,cur = cur,scale(add(scale(mul(A,cur),2*k+1),
                                 scale(prev,-k)),pow(k+1,-1,p))
    fac = pow(2,(p-1)//2,p)
    if ell == 0:
        prim = scale(add(h,scale(power(r,5),pow(3,-1,p))),fac)
    else:
        # (A^2-1) P'_ell = ell (A P_ell-P_{ell-1}).
        prim = scale(add(mul(A,cur),scale(prev,-1)),fac*pow(6*(ell+1),-1,p))
    return scale(cur,fac),prim


def convolution(f,g):
    return [sum(f[j]*g[i-j] for j in range(i+1)) % p for i in range(len(f))]


def check_branch(ip,kstar,mstar):
    n = 4*p+1
    a,b = [1],[0]
    for i in range(1,n):
        b.append(-i*a[-1] % p)
        a.append((i*pow(2,-1,p)*b[-2]-sum(a[j]*a[i-j] for j in range(1,i))) % p)
    assert not any(a[1::2]) and not any(b[::2])
    mon = {(0,0):[1]+[0]*(n-1)}
    def get(j,k):
        if (j,k) not in mon:
            mon[j,k] = convolution(a,get(j-1,k)) if j else convolution(b,get(j,k-1))
        return mon[j,k]
    def value(f):
        ans = [0]*n
        for (i,j,k),c in f.items():
            g = get(j,k)
            for l in range(n-i):
                ans[l+i] += c*g[l]
        return [x % p for x in ans]
    assert not any(value(kstar)) and not any(value(mstar))
    actual = value(ip)
    expected = [0]*n
    for j in range(2):
        expected[2*p*(j+1)] = get(3,0)[2*p*j+p-1]*pow(3,-1,p) % p
    assert actual == expected
    return actual[2*p],actual[4*p]


def cm():
    m = (p-1)//2
    # Count on b^2 = y - (4/3)y^3 over the field including the point at infinity.
    squares = [0]*p
    for x in range(p):
        squares[x*x % p] += 1
    minus = -4*pow(3,-1,p) % p
    trace = p+1-(1+sum(squares[(x+minus*x**3) % p] for x in range(p)))
    theory = 0 if m%2 else comb(m,m//2)*pow(minus,m//2,p) % p
    assert trace % p == theory
    assert (theory == 0) == (p % 4 == 3)
    return trace


def check():
    global force,h
    force = add(scale(r,2),scale(mul(u,power(r,2)),-2))
    kin = scale(power(v,2),pow(2,-1,p))
    pot = add(scale(power(r,2),-1),scale(mul(u,power(r,3)),2*pow(3,-1,p)))
    h = rescale(add(kin,pot),2)
    K = iterate(r,p)
    M = iterate(v,p)
    L = add(kin,scale(pot,-1))
    I = add(mul(v,K),scale(iterate(L,p-1),-1))
    assert diff(I,2) == K and diff(I,1) == scale(M,-1) and iterate(I,1) == {}
    assert iterate(M,1) == mul(add(scale(one,2),scale(mul(u,r),-4)),K)
    assert all(2*i+k<=p and 2*j+3*k<=p+2 for i,j,k in K)
    assert all(2*i+k<=p+1 and 2*j+3*k<=p+3 for i,j,k in M)
    ell = (p-1)//6
    hh,prim = legendre_and_primitive(ell)
    ks,ms,ii = rescale(K,1),rescale(M,1),rescale(I,2)
    assert at_zero(ks) == mul(hh,v)
    assert at_zero(ms) == mul(hh,add(scale(r,2),scale(power(r,2),-2)))
    assert at_zero(ii) == prim
    n1,n2 = check_branch(rescale(I,0),ks,ms)
    print(p,ell,len(K),len(M),len(I),n1,n2,cm())


one,u,r,v = ({key:1} for key in [(0,0,0),(1,0,0),(0,1,0),(0,0,1)])
if __name__ == "__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    print("p ell terms(K) terms(M) terms(I) [t^p]I [t^(2p)]I CM_trace")
    for p in primes(43):
        check()
    for p in primes(2000):
        cm()
    print("CM point counts",len(primes(2000)),"primes in [5,2000]")

