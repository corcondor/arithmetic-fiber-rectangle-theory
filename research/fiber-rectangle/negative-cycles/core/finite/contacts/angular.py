"""Leading coefficients from elliptic labels, using finite-field arithmetic.

Works for the primes of degree at most 302 in the time-equation table.
The eighth example, at 43, includes distinct energies with opposite slopes.
"""
from flint import fq_default_poly_ctx
from contact import hasse, profile
from itertools import combinations
from math import prod

PRIMES=(13,17,19,23,29,31,41,43)


def in_base(v,p):
    assert v**p==v
    return next(i for i in range(p) if v==i)


def local(p,verbose=False):
    H,L=hasse(p)
    # Supersingular j is in the quadratic field. We need at most two
    # more conjugates here. Verify splitting directly each time.
    P=fq_default_poly_ctx(p,4,'z')
    F=P.base_field()
    q=len(H)-1
    k=(p+1)//2
    roots=P(H).roots()
    assert len(roots)==q and all(m==1 for h,m in roots)
    E=[h for h,m in roots]
    S=[P(L)(h) for h in E]
    assert all(x!=0 for x in S)
    for h,x in zip(E,S):
        assert x*81==(729*h*h-1)*P(H).derivative()(h)
    c=[-3*x**2 for x in S]
    b=[-2*y*x*pow(-3,k,p) for y,x in zip(c,S)]
    B=prod(c,start=F(1))
    mark=F((-1)**q)/B
    e=[p+k-1]*q
    g=[k*t for t in b]
    seen=[0]*3
    for i,j in combinations(range(q),2):
        # u is the initial coefficient of T_j(y)-T_i(y).
        if c[i]!=c[j]:
            r=0
            u=c[j]-c[i]
            seen[0]+=1
        elif S[i]!=S[j]:
            r=k
            u=b[j]-b[i]
            seen[1]+=1
        else:
            r=k+3
            u=b[i]*k*27*(E[j]-E[i])/F(28)
            seen[2]+=1
        assert u!=0
        e[i]+=p+r
        e[j]+=p+r
        g[i]*=u
        g[j]*=-u
    order=q+sum(e)
    assert order==profile(p)
    ac=prod((v/a**n for v,a,n in zip(g,c,e)),start=F(1))/B**(q+1)
    d=p*q+1
    disc=(-1)**(d*(d-1)//2)*ac/mark
    a,m,delta=map(lambda x:in_base(x,p),(ac,mark,disc))
    i,j=pow(a,k-1,p),pow((-3*H[-1])**q,k-1,p)
    assert i==j and (order%2==0 and i==1)==(p%4==1)
    assert (sum(e)%2)==0
    if verbose:
        print(p, *seen, order, m, delta, a, i if i==1 else -1,
              int(order%2==0 and i==1))
    return order,m,delta,a


def main():
    print('p unequal-square opposite equal order mark disc resultant character square')
    for p in PRIMES:
        z=local(p,True)
        if p==41:
            assert z==(1728,37,9,36)


if __name__=='__main__':
    main()
