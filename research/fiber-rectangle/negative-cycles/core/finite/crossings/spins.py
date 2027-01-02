"""Star trace via direct rational spin matrices and independent characters."""
from collections import Counter
from itertools import product
from math import prod, factorial
from fractions import Fraction as Q


def spinmatrix(b, signs, center=1):
    # Degree-b monomials z0^(b-j) z1^j. Similar to the Hermitian
    # representation. J_+=z0 d/dz1; J_-=z1 d/dz0.
    bs=(center,*b)
    states=list(product(*(range(n+1) for n in bs)))
    ind={s:i for i,s in enumerate(states)}
    A=[Counter() for _ in states]
    for s,col in ind.items():
        for i,t in enumerate(signs,1):
            A[col][col] += t*(center-2*s[0])*(bs[i]-2*s[i])
            for j,k in [(0,i),(i,0)]:
                if s[j] and s[k]<bs[k]:
                    a=list(s)
                    a[j]-=1
                    a[k]+=1
                    A[ind[tuple(a)]][col]+=2*t*s[j]*(bs[k]-s[k])
    return [{k:v for k,v in row.items() if v} for row in A]


def traces(b, signs, upto=13, center=1):
    A=spinmatrix(b,signs,center)
    z=len(A)
    y=[{i:1} for i in range(z)]
    for k in range(1,upto+1):
        T=[Counter() for _ in range(z)]
        for i,row in enumerate(A):
            for j,v in row.items():
                for p,c in y[j].items():
                    T[i][p]+=v*c
        y=T
        if k%2:
            yield Q(sum(y[i][i] for i in range(z)),z)


def character(b,signs):
    # -sinh(z)^2 * sum_i s_i chi'_i(z) prod_{j!=i} chi_j(z)
    # in the exponential basis. Denominators are 4 prod(b_j+1).
    tab=Counter()
    for mu in product(*(range(-v,v+1,2) for v in b)):
        d=sum(mu)
        wt=sum(t*j for t,j in zip(signs,mu))
        for step,mul in ((-2,-1),(0,2),(2,-1)):
            tab[d+step]+=mul*wt
    return tab,4*prod(v+1 for v in b)


def sector(b,order=13,center=1):
    out=[0]*((order+1)//2)
    for signs in product([-1,1],repeat=len(b)):
        for i,t in enumerate(traces(b,signs,order,center)):
            out[i]+=t*prod(signs)
    return [c/(factorial(2*i+1)*2**len(b)) for i,c in enumerate(out)]


def run():
    for b in [(1,),(2,),(3,),(1,1),(2,1),(1,1,1),(1,2,3),(0,1,2,1),
              (1,1,1,1),(1,1,1,1,1)]:
        for signs in product([-1,1],repeat=len(b)):
            T,den=character(b,signs)
            for i,m in enumerate(traces(b,signs)):
                assert m==Q(sum(c*t**(2*i+1) for t,c in T.items()),den)
        print("signed odd traces",b,"through power 13, signs",2**len(b),"OK")
    for d in (0,1,2,3,4,5):
        a=sector((1,1,1),11,d)
        print("center twice-spin",d,"Walsh coefficient at z^1,3,...,11",*a)
        u=d*(d+2)
        assert a[4]==Q(-4*u*(u-3)*(5*u-36),315)
        if d==1:
            assert not any(a)
    for b,d in [((1,2,3),1),((1,1,2),2),((1,2,2),3),((1,1,3),2)]:
        u=d*(d+2)
        a=sector(b,9,d)
        v=prod(Q(t*(t+2),3) for t in b)
        assert not any(a[:4]) and a[4]==v*Q(-4*u*(u-3)*(5*u-36),315)
        print("general Casimir check",b,d,a[4])
    print("all tests passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    run()
