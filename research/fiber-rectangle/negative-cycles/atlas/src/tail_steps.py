"""Improvements of the full-vector bound on complete graphs (Secs. 15.1-15.7).

Default: exact integer and rational arithmetic, using moments.moment_data.
The optional --fast flag factors (12). --more also tests larger covers.
Both versions are checked against the original calculation. No external modules.
"""
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, gcd, isqrt, perm
from fractions import Fraction
from cover import divisor, direct
from moments import moment_data, actual, falling
import sys
if not __debug__:
    raise RuntimeError("Run without -O")


@lru_cache(None)
def tail_g(n,k,s):
    """Reduced g', without s! or 2**s. j=n-s. Primes other than 2
    contribute exactly the odd part of (j-2k-1)!."""
    assert 3*k<=n and 0<=s<k
    j=n-s
    m=j-2*k-1
    extra=min((i-1)+((j-i-1)-(j-i-1).bit_count())-(m-m.bit_count())
              for i in range(s+1,2*k+1))
    return factorial(m)<<extra


def exact_factor(n,k,j):
    if j<=2*k:
        return 1
    s=n-j
    pop=max((j-i-1).bit_count() for i in range(1,2*k+1))
    restricted=max((j-i-1).bit_count() for i in range(s+1,2*k+1))
    return 1<<(s+pop-restricted)


def shape_tests(n,k):
    # The s-th finite difference of each path coefficient computed directly.
    for s in range(k):
        j=n-s
        g=0
        for i in range(1,2*k+1):
            for p in range(1,min(i,k)+1):
                a=((-2)**(i-1))*(2**(p-1))*factorial(n-i-p)
                d=a*sum((-1)**(s-w)*comb(s,w)*falling(j+w-i-1,p-1)
                        for w in range(s+1))
                assert d==((-2)**(i-1)*2**(p-1)*factorial(j-i-1)
                           *factorial(s)*comb(p-1,s))
                g=gcd(g,d)
        assert g==tail_g(n,k,s)*factorial(s)*(1<<s)
        old=factorial(s)*divisor(j,k)
        assert g==old*exact_factor(n,k,j)


def sign_tests(n,k):
    """Direct enumeration of all signings meeting the cover in small orders."""
    edges=[e for e in combinations(range(n),2) if e[0]<k]
    check=[{} for j in range(k)]
    data=list(moment_data(n,k))
    base=None
    for mask in range(1<<len(edges)):
        v=direct(n,[e for i,e in enumerate(edges) if mask>>i&1])
        z=actual(n,k,v)[:k][::-1]
        base=z if base is None else base
        for s in range(k):
            j,_,step=data[k-1-s]
            assert j==n-s
            a=step*exact_factor(n,k,j)
            key=tuple(z[:s])
            assert check[s].setdefault(key,z[s]%a)==z[s]%a
            diff=sum((-1)**(s-w)*comb(s,w)*(z[s-w]-base[s-w])
                     for w in range(s+1))
            assert diff%a==0
    print('direct',n,k,1<<len(edges),'signings: new spacings OK',flush=True)


def ivceil(num,den):
    y=isqrt(num//den)
    return y+(y*y*den!=num)


def bounds(n,k,data):
    """Return floors of binary logarithms of three certified lower bounds."""
    assert len(data)==3*k-2 and n>=3*k
    t=n-k
    a=k*t+comb(k,2)
    rho=Fraction(2*k*sum(comb(t,i) for i in range(k+1)),1<<t)
    assert rho<1
    # 2*pi*e < 427/25. Track the square of the entropy estimate exactly.
    # Bound the real expression from the safe side. Work with fixed-point
    # integers, rounding p0 down and each factor up, with 80 fractional bits.
    D=1<<80
    p0=(D*(rho.denominator-rho.numerator))//rho.denominator
    assert p0>0
    V=1
    before=after=1
    for j,v,step in data:
        changed=step*exact_factor(n,k,j)
        w=isqrt(8*len(data)*v)
        before*=1+w//step
        after*=1+w//changed
        unit=p0*changed**2
        V*=1+(427*D*(12*D*v+unit)-1)//(300*unit)
    num=(1<<a)
    den=2*(1<<k)*factorial(n)
    count1=(num-1)//(den*before)+1
    count2=(num-1)//(den*after)+1
    count3=ivceil((p0*num)**2*D**len(data),V*(D*(1<<k)*factorial(k)*factorial(t))**2)
    assert count1<=count2
    return tuple(x.bit_length()-1 for x in (count1,count2,count3))


def calc(n,k):
    """Rearrange (12), factoring out the factorial of (n-3k).
    The matrices for short lengths and long lengths differ. All arithmetic
    is exact. An independent comparison is made with moments.moment_data.
    """
    t=n-k
    base=n-3*k
    fac=[1]
    for i in range(1,3*k+1):
        fac.append(fac[-1]*(base+i))
    ff=[factorial(i) for i in range(k+1)]
    pk=[perm(k,r) for r in range(k+1)]
    pt=[perm(t,v) for v in range(2*k+1)]
    sq=[w*w for w in fac]
    vals=[0]*(2*k+1)
    tail=[0]*k
    for j in range(3,2*k+1):
        vals[j]=sq[3*k-j]*sum(pk[r]*pt[j-r]*comb(r,j-r)//(2*r)
                                 for r in range((j+1)//2,min(j,k)+1))
    # Multiplying by k! cancels every component factorial. Use the identity
    # (t)_u * ((t-u)!/base!)^2 = fac[2*k]*fac[2*k-u].
    for r in range(1,k+1):
        row=[0]*(2*k+1)
        long=[0]*r
        for p in range(1,r+1):
            weight=comb(r-1,p-1)*(ff[k]//ff[p])<<(p-1)
            for d in range(r-p+1):
                h=r+p+d
                u=2*p+d
                z=weight*comb(r-p,d)*fac[2*k-u]
                # short j goes down from h. (j-h-1)_{p-1} squared.
                g=z*ff[p-1]**2
                for i in range(h-2):
                    j=h-i
                    row[j]+=g
                    g=g*((p+i)**2)//((i+1)**2)
                # long j increases, q=k-s runs from 1 through r.
                v=t-h
                q0=max(1,p-v)  # earlier falling factorials are zero
                g=z*perm(v+q0-1,p-1)**2
                for q in range(q0,r+1):
                    long[q-1]+=g
                    g=g*(v+q)**2//(v+q-p+1)**2
        for j in range(3,2*r+1):
            val=row[j]*fac[2*k]*pk[r]*perm(n-j,k-r)**2
            add,rem=divmod(val,2*ff[k])
            assert rem==0
            vals[j]+=add
        for q in range(1,r+1):
            s=k-q
            val=long[q-1]*fac[2*k]*pk[r]*(ff[s]//ff[r-q])**2
            add,rem=divmod(val,2*ff[k])
            assert rem==0
            tail[q-1]+=add
    for q in range(1,k+1):
        s=k-q
        j=n-s
        m=j-2*k-1
        shift=min(j-2-(j-i-1).bit_count()-(m-m.bit_count())
                  for i in range(1,2*k+1))
        yield j,tail[q-1],(fac[q-1]*ff[s])<<(shift+1)
    for j in range(3,2*k+1):
        yield j,vals[j],2*divisor(j,k)*fac[3*k-j]


def selfcheck(direct_test=False):
    tests=[(n,k) for n in range(3,33) for k in range(1,n//3+1)]
    tests.extend([(48,11),(51,17),(77,19),(128,18),(617,12)])
    for n,k in tests:
        shape_tests(n,k)
        assert list(calc(n,k))==list(moment_data(n,k)),(n,k)
    print('Unscaled differences and all scaled variances checked for',len(tests),'pairs.',flush=True)
    if direct_test:
        for n in range(3,7):
            for k in range(1,n//3+1):
                sign_tests(n,k)


if __name__=="__main__":
    selfcheck('--quick' not in sys.argv)
    if '--quick' in sys.argv:
        sys.exit(0)
    print('n k old_log2 refined_log2 entropy_log2',flush=True)
    pairs=[(384,6),(512,9),(768,12),(1024,16),(1536,24),(2048,32),(3072,46),(4096,58)]
    if '--more' in sys.argv:
        pairs.extend([(576,16),(768,20),(1024,26),(1536,36),(2048,46),(3072,63),(4096,81)])
    for n,k in pairs:
        data=list(calc(n,k)) if '--fast' in sys.argv else list(moment_data(n,k))
        print(n,k,*bounds(n,k,data),flush=True)
