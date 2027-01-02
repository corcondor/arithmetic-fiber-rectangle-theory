"""An exact finite lower bound via centred second moments of the short
remainder and the last k terms. Run with Python >= 3.10, no dependencies.

The formulas in moment_data use only path-forest and cycle shapes. The
small-order check independently evaluates every signing by enumerating cycles.
"""
from math import comb, factorial, isqrt, perm
from cover import divisor, bound, direct
from fractions import Fraction
from itertools import combinations, permutations
if not __debug__:
    raise RuntimeError("Run without -O")


def falling(m,d):
    if d<0:
        raise ValueError
    if m<0:
        return (-1)**d*perm(-m+d-1,d)
    return perm(m,d)


def moment_data(n,k):
    """Return tuples (length, variance, lattice spacing), all integers.

    Scale all entries by 1/(n-3k)! after multiplying by (n-j)!.
    For j<=2k we subtract the extrapolated tail polynomial. For j>n-k
    take the centred tail itself. Each spacing is conditional on the tail
    at short lengths. The ORTHOGONAL signs are the actual sign variables
    on edges meeting the cover, not the indicators of negative edges.
    """
    assert 1<=k and 3*k<=n
    t=n-k
    short=list(range(3,2*k+1))
    tail=list(range(n-k+1,n+1))
    J=short+tail
    var={j:0 for j in J}
    # fac[v]=(n-3k+v)!/(n-3k)!.
    fac=[1]
    for i in range(1,3*k+1):
        fac.append(fac[-1]*(n-3*k+i))
    for j in short:
        # Cycles made only of random edges. Root at one of the r cover vertices.
        for r in range((j+1)//2,min(j,k)+1):
            z=perm(k,r)*perm(t,j-r)*comb(r,j-r)
            assert z%(2*r)==0
            var[j]+=z//(2*r)*fac[3*k-j]**2
    # h random edges, p path components, r cover vertices.
    # The coefficient squared factors into terms indexed by (h,p), (r,j), (h,p,r).
    for r in range(1,k+1):
        masks=[(j,perm(n-j,k-r)**2) for j in short+tail if n-j>=k-r]
        for p in range(1,r+1):
            fixed=perm(k,r)*comb(r-1,p-1)
            den=2**p*factorial(p)
            for h in range(r+p,2*r+1):
                u=h+p-r
                top=fixed*perm(t,u)*comb(r-p,u-2*p)
                assert top%den==0
                number=top//den
                coeff=(1<<(p-1))*fac[2*k-u]
                weight=number*coeff*coeff
                for j,factor in masks:
                    if h<j<=2*k:
                        continue
                    v=falling(j-h-1,p-1)
                    var[j]+=weight*factor*v*v
    for j in tail+short:
        if j in short:
            spacing=2*divisor(j,k)*fac[3*k-j]
        else:
            # g_j is a multiple of (j-2k-1)!, which is a multiple of (n-3k)!.
            g=divisor(j,k)
            reduced,rem=divmod(g,factorial(n-3*k))
            assert rem==0
            spacing=2*reduced*factorial(n-j)
        yield j,var[j],spacing


def improved(n,k):
    possible=1
    for _,v,step in moment_data(n,k):
        # Chebyshev and a union bound leave at least half of all signings.
        # The interval [-sqrt(x),sqrt(x)] contains at most
        # 1+floor(2*sqrt(x)/step) values with spacing >=step.
        possible*=1+isqrt(8*(3*k-2)*v)//step
    signings=1<<(k*(n-k)+comb(k,2))
    denom=2*possible*factorial(n)*(1<<k)
    return (signings+denom-1)//denom


def actual(n,k,v):
    """Centred values and interpolation, given a complete NCV."""
    def centred(j):
        return (perm(n,j)-perm(n-k,j))//(2*j)-2*v[j-3]
    def unscaled(j):
        return centred(j)*factorial(n-j)
    def interp(j):
        m=n-k+1
        return sum((-1)**a*comb(m-j+a-1,a)*comb(n-j,k-1-a)*unscaled(m+a)
                   for a in range(k))
    C=factorial(n-3*k)
    values=[]
    for j in range(n-k+1,n+1):
        x,y=divmod(unscaled(j),C)
        assert y==0
        values.append(x)
    for j in range(3,n-k+1):
        d=unscaled(j)-interp(j)
        if j<=2*k:
            x,y=divmod(d,C)
            assert y==0
            values.append(x)
        else:
            assert d==0
    return values


def tests(n,k):
    E={pair:1<<i for i,pair in enumerate(p for p in combinations(range(n),2) if p[0]<k)}
    N=1<<len(E)
    # Direct cycles and sign transform, independently of the shape formulas.
    D=[]
    for j in range(3,n+1):
        a=[0]*N
        for S in combinations(range(n),j):
            for order in permutations(S[1:]):
                if order[0]>order[-1]:
                    continue
                C=(S[0],)+order
                mask=sum(E.get(tuple(sorted((C[i-1],C[i]))),0) for i in range(j))
                a[mask]+=1
        m=1
        while m<N:
            for j0 in range(0,N,2*m):
                for z in range(j0,j0+m):
                    a[z],a[z+m]=a[z]+a[z+m],a[z]-a[z+m]
            m*=2
        D.append([(a[0]-z)//2 for z in a])
    expected=list(moment_data(n,k))
    data=list(zip(*(actual(n,k,v) for v in zip(*D))))
    assert len(data)==len(expected)
    for (j,v,step),xs in zip(expected,data):
        assert sum(xs)==0
        assert sum(x*x for x in xs)==N*v,(n,k,j,v,sum(x*x for x in xs)//N)
        if j>n-k:
            assert len({x%step for x in xs})==1
        else:
            buckets={}
            for i,x in enumerate(xs):
                key=tuple(a[i] for a in data[:k])
                assert buckets.setdefault(key,x%step)==x%step
    print("n",n,"k",k,N,"signings: all means, variances, conditional spacings OK",flush=True)


if __name__=="__main__":
    for n in range(3,9):
        for k in range(1,n//3+1):
            tests(n,k)
    # Higher-order interpolation with an independent path calculation.
    from random import Random
    rng=Random(20261228)
    for n,k in ((10,3),(13,4),(16,5)):
        for _ in range(3):
            v=direct(n,[e for e in combinations(range(n),2) if e[0]<k and rng.getrandbits(1)])
            actual(n,k,v)
        print("n",n,"k",k,"polynomial check OK",flush=True)
    for n,k in ((1024,16),(2048,32),(4096,58)):
        B=improved(n,k)
        print("n",n,"k",k,"M_n >= 2^"+str(B.bit_length()-1),flush=True)
