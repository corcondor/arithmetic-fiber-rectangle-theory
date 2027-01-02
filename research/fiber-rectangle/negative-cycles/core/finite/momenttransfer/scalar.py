"""Exact checks of the full scalar on unequal marks. Python 3.10+, standard library.

The inputs are the differences d_i of successive quadratic roots.  The marks
are z_i=d_i(1+e(sum_{j>i} d_j - sum_{j<i} d_j)), e=1/N.  Both computations
keep d fixed and obtain coefficients in e independently.  The ordered edge
lists on the left include all orientations and loops.

At e^n, after dividing out prod d_i, each side is a polynomial in d of
total degree at most 2n.  On the left, the l edges give 2l powers at
most, and the prefactor costs two powers for order two.  Division is exact
since a nonzero sigma_i requires at least one incident edge.  On the right
the logarithm of the gamma ratio at e^j is a polynomial in Z=sum d_i
of degree at most j+1, by the shifted logarithmic Stirling expansion.
At integral Z the finite product below computes it exactly. Exponentiation
gives at most 2n, and all remaining nonconstant mark factors have degree at
most their order.  Thus the positive simplex d_i=1+a_i, a_i>=0, sum a_i<=2n
determines all coefficients through n by multivariate Newton interpolation.
Signed, zero-total and zero-component probes are additional direct checks.
"""
from collections import Counter
from itertools import product
from math import comb, factorial, prod

if not __debug__:
    raise RuntimeError("Run without -O.")

def simplex(k, n):
    if not k:
        yield ()
        return
    for j in range(n+1):
        for tail in simplex(k-1,n-j):
            yield (1+j,)+tail

def ordered_lists(k, n):
    # Combine identical summands by counting their degrees and shifts.
    grouped=Counter()
    for edges in product(range(k*k), repeat=n):
        a,b,s=([0]*k for _ in range(3))
        for edge in edges:
            i,j=divmod(edge,k)
            a[i]+=1
            b[j]+=1
            if i>j:
                s[i]+=1
                s[j]-=1
        grouped[tuple(zip(a,b,s))]+=1
    assert sum(grouped.values())==k**(2*n)
    return grouped

def times(p, a):
    # Multiply by 1+a*e in the truncated ring.
    for i in reversed(range(1,len(p))):
        p[i]+=a*p[i-1]

def over(p, a):
    for i in range(1,len(p)):
        p[i]-=a*p[i-1]

def contractions(d, groups, n):
    local=[]
    for x in d:
        up=[1]
        down=[1]
        for i in range(n):
            up.append(up[-1]*(x+i))
            down.append(down[-1]*(x-i))
        local.append({(a,b,s):up[a]*down[b]*(x+s)
                      for a in range(n+1) for b in range(n+1)
                      for s in range(-b,a+1)})
    r=[0]*(n+1)
    for l,group in enumerate(groups):
        v=sum(mult*prod(t[key] for t,key in zip(local,pattern))
              for pattern,mult in group.items())
        assert v%factorial(l)==0
        term=[0]*(n+1)
        term[l]=(-1)**l*(v//factorial(l))
        for j in range(1,l+1):
            over(term,j)
        r=[a+b for a,b in zip(r,term)]
    z=sum(d)
    return [v-(z*z*r[j-2] if j>=2 else 0) for j,v in enumerate(r)]

def formula(d, n):
    z=sum(d)
    r=[prod(d)]+[0]*n
    for i in range(len(d)):
        times(r,sum(d[i+1:])-sum(d[:i]))
        over(r,-i)
    # Gamma(N+1)^2 / (Gamma(N+1-Z) Gamma(N+1+Z)), integral Z.
    for j in range(abs(z)):
        times(r,-j)
        over(r,j+1)
    times(r,z)
    times(r,-z)
    return r

def check(k,n,extras):
    groups=[ordered_lists(k,l) for l in range(n+1)]
    def compare(d):
        assert len(d)==k
        left=contractions(d,groups,n)
        right=formula(d,n)
        assert left==right,(d,left,right)
        return left
    count=0
    for d in simplex(k,2*n):
        compare(d)
        count+=1
    assert count==comb(k+2*n,k)
    print("k",k,"through order",n,"simplex nodes",count,"PASS")
    for d in extras:
        print(" d",d,"Z",sum(d),"coefficients",*compare(d))

if __name__=="__main__":
    check(2,6,[(1,-1),(-2,3),(-4,-1)])
    check(3,4,[(1,-3,2),(4,-1,-2),(-6,1,2),(3,0,-1)])
    check(4,4,[(3,-5,4,-2),(-1,-2,4,5),(1,-5,0,1)])
    check(5,3,[(1,2,3,4,-10),(-1,-3,2,4,-5)])
