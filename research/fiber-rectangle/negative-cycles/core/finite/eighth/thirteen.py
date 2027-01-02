"""A full first 13-adic layer for the original single word. Python 3.10+."""
from math import comb, factorial
from pathlib import Path
import sys

# In the series of notes this script sits in eighth/ beside ../sixth/.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'sixth'))
from lift import ordinary, paths, convolution


p = 13
h = p*p
P = p*h
digits = 5
M = p**(digits+1)


def quotient(a, b):
    """b>0. All p-parts cancel, and a has the required guard digits."""
    while b % p == 0:
        assert a % p == 0
        a //= p
        b //= p
    return a*pow(b, -1, M) % M


def fixed(seed, K):
    """Solve U=seed+K R_0(D)U, R_0(i)=-2i(i+1), modulo 13."""
    a = [x % p for x in seed]
    b = [0]*len(a)
    def solve(l, t):
        if t == l+1:
            b[l] = -2*l*(l+1)*a[l] % p
            return
        u = (l+t)//2
        solve(l,u)
        c = convolution(b[l:u], [x % p for x in K[:t-l-1]], p)
        for i in range(u,t):
            a[i] = (a[i]+c[i-l-1]) % p
        solve(u,t)
    solve(0,len(a))
    return a


def adjacent(r, B, cube):
    """Independently evaluate p*S_{r+P} through the ordinary forward recursion."""
    m = r+P
    guard = p*M
    c = [p*v % guard for v in B[:m]]
    weights = [0]*m
    K = [v % guard for v in cube[:m]]
    def solve(l,t):
        if t == l+1:
            i = l+1
            if i == r:
                assert c[l] % p == 0
                weights[l] = (c[l]//p)*(i//p)**2 % M
            elif i<m:
                weights[l] = quotient(i*i, m-i)*c[l] % guard
            return
        u = (l+t)//2
        solve(l,u)
        a = convolution(weights[l:u],K[:t-l-1],guard)
        for i in range(u,t):
            c[i] = (c[i]+2*(i+2)*a[i-l-1]) % guard
        solve(u,t)
    solve(0,m)
    return c[-1] % M


def reverse(m, beta, K):
    """Clear a factor p*j on reaching distance j*P. Return F(q) and denominator."""
    q = m//P
    weight = [p**i*factorial(i) for i in range(q+1)]
    z = [0]*m
    z[0] = 1
    sums = [0]*m
    def solve(l,t):
        if t == l+1:
            if l:
                i = m-l
                d = l if l%P else h
                z[l] = sums[l]*quotient(2*i*i*(i+1), d) % M
            return
        u = (l+t)//2
        solve(l,u)
        # Each pair i<d receives the product of all p*j with i<j*P<d.
        mid = weight[(u-1)//P]
        xs = [z[i]*(mid//weight[i//P]) % M for i in range(l,u)]
        a = convolution(xs,K[:t-l-1],M)
        for d in range(u,t):
            sums[d] = (sums[d]+a[d-l-1]*(weight[(d-1)//P]//mid)) % M
        solve(u,t)
    solve(0,m)
    num = sum(z[d]*beta[m-d]*(weight[q]//weight[d//P]) for d in range(m)) % M
    den = z[q*P]
    assert den%p == pow(8*(m//p)**2,q,p)
    return num*pow(den,-1,M) % M, num


def root(ys):
    coeff = []
    while ys:
        assert ys[0] % (p**len(coeff)) == 0
        coeff.append(ys[0])
        ys = [(b-a)%M for a,b in zip(ys,ys[1:])]
    slope = coeff[1]//p % p
    assert coeff[0]%p == 0 and slope
    def value(q):
        return sum(a*comb(q,i) for i,a in enumerate(coeff)) % M
    x = 0
    for t in range(digits):
        assert value(x) % (p**(t+1)) == 0
        x += p**t * (-(value(x)//(p**(t+1)))*pow(slope,-1,p) % p)
    assert value(x) == 0
    return slope, x


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    n = (digits+1)*P
    assert n+1 < p**4
    b, cube = ordinary(n,M*p**3)
    K = [x%M for x in cube]  # K[i-1] is the coefficient of x^i.
    beta = [0]+[quotient(v,i+1) for i,v in enumerate(b,1)]
    C = fixed(beta[:P+1],K)
    H = fixed([0]+K[:P],K)
    hs = H[::h]
    print('H at multiples of 169',*hs[1:])
    assert (hs[p]-hs[1])%p == 4
    holes = []
    coverage = 0
    for k in range(1,h):
        if k % p == 0:
            continue
        j, b0 = k % p, k//p
        w = 2*j*j % p
        d = []
        for l in range(b0+1):
            t = sum(d[i]*pow(b0-i,-1,p)*hs[l-i] for i in range(l))
            d.append((C[p*j+l*h]+w*t)%p)
        if d[-1] == 0:
            holes.append(k)
        else:
            coverage += 1
        if k < p:
            # Check representative unit cases directly against the moving paths.
            assert d[-1] == paths(p*k,M,b,K)%p
    assert holes == [18,47,90,96,108,157,162]
    print('unit classes',coverage,'exceptional',len(holes))
    print('k   F(0) mod 13^3   F(1) mod 13^2   slope mod 13   root mod 13^5')
    for k in holes:
        r = p*k
        ys,nums = zip(*(reverse(r+q*P,beta,K) for q in range(digits+1)))
        assert adjacent(r,b,cube) == nums[1]*(r+P+1)%M
        assert ys[0] == paths(r,M,b,K)*pow(r+1,-1,M)%M
        slope,x = root(ys)
        print(k,ys[0]%P,ys[1]%h,slope,x)
    print('all 156 classes checked')


if __name__ == '__main__':
    main()
