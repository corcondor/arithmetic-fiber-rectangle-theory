"""Exact local transport check for arch.md. Python 3.10+, standard library."""
from collections import defaultdict
from fractions import Fraction as Q
from math import comb, factorial as fac
from pathlib import Path
import sys

root = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(root / 'fourth'), str(root / 'eleventh')]
from intervals import lie
from layers import kernel


def kernels(n):
    """K, U in (2), (3), by homogeneous parts. List index i denotes s^i v^(d-i)."""
    jump, B = kernel(n+1)
    lim = 2*n-1
    a = [Q(1)]
    for j in range(1,n+1):
        a.append(a[-1]*Q(3-2*j,2*j))
    K = [[Q(0)]*(d+1) for d in range(lim+1)]
    K[1] = [Q(-4), Q(3,2)]
    # k = I^2 alpha_3. The degree d=2m+1 term comes from x^m in A^3.
    for m in range(1,n):
        d = 2*m+1
        c = Q(jump[m+1]*2**m, fac(d))
        for i in range(d+1):
            j = d-i
            # k(s-v) + (s/2) k'(s-v), then apply (v d/dv + 1)^2.
            K[d][i] += c*(-1)**j*comb(d,i)*(1+Q(i,2))*(1+j)**2

    U = [[Q(0)]*(d+1) for d in range(lim+1)]
    for d in range(1,lim+1,2):
        row = U[d]
        for r in range(d//2+1):
            for i,c in enumerate(K[d-2*r]):
                row[i+2*r] += a[r]*c
        for m in range(1,d-1,2):
            k = d-1-m
            for i,c in enumerate(U[m]):
                j = m-i
                for p,b in enumerate(K[k]):
                    f = c*b/(j+p+1)
                    row[i+j+p+1] += f
                    row[i] -= f
        if d>=3:
            for i,c in enumerate(U[d-2]):
                row[i+2] -= Q(i,2)*c
                row[i] -= Q(d-i,2)*c
        U[d] = [2*x/(d+1) for x in row]
    return a,K,U,B,jump


def act(a,U,m,j):
    """Coefficient s^(2m) on acting on s^(2j)."""
    d = 2*(m-j)-1
    return a[m-j]+sum(c/(d-i+2*j+1) for i,c in enumerate(U[d])) if d>=1 else a[0]


def local(n=22):
    a,K,U,B,jump = kernels(n)
    q = [Q(0),Q(1,2)]+[Q(0)]*n
    # Full matrix of (2) on even monomials, including the column indexed by 0.
    for m in range(1,n+1):
        for j in range(m):
            x = act(q,K,m,j)+(j if m==j+1 else 0)
            expected = Q(2*(m+1)*j*j*jump[m-j]*2**(m-j)*fac(2*j),fac(2*m))
            assert x==expected
    print('Borel kernel agrees with every monomial column through s^'+str(2*n))
    f = [Q(0)]
    for m,L,_ in lie(n):
        f.append(Q(2**m*L,4**(m-1)*fac(m-1)*fac(2*m)))
        left = sum(act(a,U,m,j)*Q(2**j*B[j],fac(2*j)) for j in range(1,m+1))
        right = sum((-1)**(m-j)*comb(m-1,j-1)*f[j] for j in range(1,m+1))
        assert left==right
    print('Transmutation integral vs direct interval leading terms: 1..'+str(n))
    print('F coefficients 1..6', *f[1:7])


def samples(n=160):
    K,H = kernel(n)
    changes = []
    prev = 1
    for r in range(1,n+1):
        L = H[r]*4**(r-1)
        if L*prev<0:
            changes.append(r)
        prev = L
        if r in (8,16,32,64,96,128,160):
            c = Q(abs(L)*2**r,4**(r-1)*fac(r-1)*fac(2*r))
            assert 0<c<1
            # 10-decimal lower endpoint for |[z^r] F|^(1/r) by integer arithmetic.
            lo,hi = 0,10**10
            b = c.numerator*10**(10*r)
            while hi-lo>1:
                mid = (lo+hi)//2
                if mid**r*c.denominator<=b:
                    lo = mid
                else:
                    hi = mid
            assert lo**r*c.denominator<=b<hi**r*c.denominator
            print(r,'0.'+str(lo).zfill(10))
        if r<n:
            for j in range(n,r,-1):
                H[j] = (j-r)*H[j]+2*(j+1)*sum(i*i*K[j-i]*H[i] for i in range(r,j))
    print('Sign changes through',n,'at',*changes)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    local()
    samples()
