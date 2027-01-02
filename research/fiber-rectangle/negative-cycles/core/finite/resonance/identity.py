"""Exact tests of adjoint.md, paths.md and three.md. No third-party packages."""
from fractions import Fraction as Q
from math import comb, factorial, prod
from itertools import product
from verify import adjoint

if not __debug__:
    raise SystemExit("Enable assertions")


def forward(d, e, M):
    """Forward integers, coefficients not divided by powers of 4."""
    s, t = d+2, e-d-2
    g = [0, 1]
    for n in range(2, M+1):
        g.append(2*sum(comb(n-2,i-1) * i**d * (2*(n-i)-s*i)*g[i]*g[n-i]
                       for i in range(1, n)))
    h = [i**e*g[i] for i in range(M+1)]
    L = [0, h[1]]
    for r in range(1, M):
        h = [0]*(r+1) + [
            h[n]+2*sum(comb(n-r-1,i-r) * ((s*i+t*(n-i))*n**d -
                      (2*i+t*(n-i))*(n-i)**d)*h[i]*g[n-i]
                      for i in range(r,n)) for n in range(r+1,M+1)]
        L.append(h[r+1])
    return g, L


def check_row(d,e,m,g,L):
    """Use C_infty=C_m and t*_m=1 for a finite version of the cut."""
    s, T = d+2, e-d
    a, beta = Q(2,s), Q(T-2,s)
    b, B, Y = [[Q(0),Q(1)] for _ in range(3)]
    for j in range(1,m):
        b.append((1-a/j)*b[j])
        B.append((1+beta/j)*B[j])
        Y.append(Q((-1)**j*g[j+1], (2*s)**j * factorial(j)**(d+1)))
    C = [Q(0)]+[Y[j]/b[j] for j in range(1,m+1)]
    for n in range(1,m):
        inc = Q(0)
        for p in range(1,n//2+1):
            fac = prod((n-l)/(n-l-a) for l in range(p)) / comb(n,p)**d
            inc += fac*(n-p)/(n-p-a) * Y[p+1]*(n-p-a*(p+1))/n * C[n-p]
            if 2*p<n:
                inc += fac * Y[p]*(p-a*(n+1-p))/n * C[n+1-p]
        assert inc==C[n+1]-C[n]
    V, U = {}, {}
    for i in range(1,m):
        for l in range(1,m-i+1):
            J = comb(i+l-1,i)
            factor = i+beta*l-(a*i+beta*l)*Q(l,i+l)**d
            u = (B[i]*b[l]/B[l]/(i*J**(d+1)) *
                 prod((l+j)/(l+j+beta) for j in range(i)) * factor)
            v = ((-1)**(l-1)*comb(m-i-1,l-1)*Y[l]*B[i] /
                 B[i+l]/(i*J**(d+1))*factor)
            assert v==(-1)**(l-1)*comb(m-i-1,l-1)*C[l]*u
            V[i,l], U[i,l] = v,u
    # Independently propagate the initial masses forward along every step.
    f = [Q(0)]+[(-1)**(j-1)*comb(m-1,j-1)*Q(j)**T*b[j]/B[j]
                for j in range(1,m+1)]
    pi = [x*y for x,y in zip(f,C)]
    for i in range(1,m):
        for l in range(1,m+1-i):
            pi[i+l] += pi[i]*V[i,l]
    Z = L[m]/(B[m]*(2*s)**(m-1)*factorial(m-1)*factorial(m)**d)
    assert pi[m]==Z
    # Restrict to l<=i+1, then restore exactly the last larger step.
    t = [Q(0)]*m+[Q(1)]
    for i in range(m-1,0,-1):
        t[i] = sum(V[i,l]*t[i+l] for l in range(1,min(i+1,m-i)+1))
    c = [x/C[m] for x in C]
    short = sum(f[j]*c[j]*t[j] for j in range(1,m+1))
    large = sum(pi[i]*sum((-1)**(l-1)*comb(m-i-1,l-1)*U[i,l]*c[l]*t[i+l]
                          for l in range(i+2,m-i+1)) for i in range(1,m))
    assert Z/C[m]==short+large
    if T==s and m>=s+1:
        P = sum(f)
        assert P==(1-a)*a**s*factorial(m-1)/prod(j-a for j in range(1,m+1))
        assert P>0
    return bool(large)


def complete(variables,M):
    h = [1]+[0]*M
    for z in variables:
        for n in range(1,M+1):
            h[n] += z*h[n-1]
    return h


def check_three():
    trials = 0
    for x,y,c in product(range(1,13),range(1,13),range(7)):
        h = complete([x,y,-c],29)
        k = complete([x*y,-c*x,-c*y],28)
        for n in range(1,29):
            assert h[n]**2-h[n-1]*h[n+1]==k[n]
            if c*(x+y)<=x*y:
                assert k[n]>=0 and h[n]>0
            trials += 1
    return trials


def main():
    cases = restored = 0
    for d in (2,4,6,8,12):
        for e in sorted(set([2,4,6,8,12,18,d+2,d*2+2,d*3+4])):
            g,L = forward(d,e,20)
            if d==2 and e==4:
                assert L[1:6]==[1,-36,1728,144000,35500032]
            if d==4 and e==6:
                assert L[3]==263808
            for m in range(2,21):
                assert adjoint(d+1,e+1,m,2*abs(L[m])+8)==L[m]%(2*abs(L[m])+8)
                if d==e:
                    assert L[m]==0
                restored += check_row(d,e,m,g,L)
                cases += 1
    print("adjoint, forward increments, transition, last large step", cases)
    print("nonzero restored terms", restored)
    print("three-variable identities and conditional sign tests",check_three())


if __name__=="__main__":
    main()
