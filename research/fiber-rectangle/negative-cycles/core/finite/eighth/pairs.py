"""Exact finite checks for pairs.md. No random-sampling assertion is tested here."""
from math import factorial, prod, isqrt
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"seventh"))
from deformation import kernel, multiplier


def prime(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))


def arithmetic(N):
    w = [0,1]
    for n in range(2,N+1):
        val = -sum(c*(2*b+2*c-3)*w[n+1-b-c]*w[b]*w[c]
                   for b in range(1,n) for c in range(1,n+1-b))
        assert factorial(n-1)*prod(range(1,2*n-2,2)) <= (-1)**(n-1)*val
        assert abs(val) <= 16**(n-1)*factorial(n-1)**4
        w.append(val)
    return w


def coefficients(w):
    """Apply the seed and triangular operator in ordinary integer powers."""
    N = len(w)-1
    b = w.copy()
    for _ in range(3):
        b = [sum(i*b[i]*w[n+1-i] for i in range(1,n+1)) for n in range(N+1)]
    k = [0]+[sum(w[i]*w[j]*w[d+2-i-j] for i in range(1,d+1)
                 for j in range(1,d+2-i)) for d in range(1,N)]
    result = [0]
    for r in range(1,N+1):
        result.append(4**(r-1)*b[r])
        for n in range(N,r,-1):
            b[n]=(n-r)*b[n]+2*(n+1)*sum(i*i*b[i]*k[n-i] for i in range(r,n))
    return result


def main():
    if not __debug__:
        raise ValueError("Keep assertions enabled")
    N,h = 74,6
    M = prod(p for p in range(5,24) if prime(p))
    star = arithmetic(N)
    w = star[:h+1]
    for n in range(h+1,N+1):
        D=M*factorial(n-1)
        xi=1
        if prime(n) and M%n:
            base=multiplier(kernel(w+[star[n]],n),n,1)
            slope=-48*D
            xi=-base*pow(slope,-1,n)%n
            assert multiplier(kernel(w+[star[n]+D],n),n,1)==(base+slope)%n
            assert multiplier(kernel(w+[star[n]+xi*D],n),n,1)==0
        assert abs(xi)<=2**n
        w.append(star[n]+D*xi)
    a,b=coefficients(star),coefficients(w)
    assert a[:h+1]==b[:h+1] and a!=b
    assert all(b[1:]) and all((x-y)%M==0 for x,y in zip(a,b))
    print("prefix",h,"modulus",M,"integer coefficients checked",N)
    print("p original extra roots | deformed extra roots")
    for p in range(5,(N+2)//2+1):
        if not prime(p):
            continue
        roots=lambda v: [j for j in range(1,p-1) if v[p+j]%p==0]
        print(p,*roots(a),'|',*roots(b))
        if not M%p:
            assert roots(a)==roots(b)
    forced=[p for p in range(5,N) if prime(p) and M%p]
    for p in forced:
        assert b[p+1]%p==0
    print("primes with forced extra root 1",*forced)


if __name__=="__main__":
    main()
