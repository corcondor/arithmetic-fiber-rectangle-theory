"""Exact finite-field factor certificate. Python 3.10+, standard library.
Use with verify.py. The polynomial convention is increasing degree.
"""
from verify import seeds, base_L, multipliers
from math import prod

if not __debug__:
    raise SystemExit('Enable assertions')


p = 23
def trim(a):
    a=[k%p for k in a]
    while a and not a[-1]:
        a.pop()
    return a


def product(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,y in enumerate(a):
        for j,z in enumerate(b):
            c[i+j]+=y*z
    return trim(c)


def rem(a,b):
    a=trim(a)
    while len(a)>=len(b):
        i=len(a)-len(b)
        s=a[-1]*pow(b[-1],-1,p)%p
        for j,d in enumerate(b):
            a[i+j]-=s*d
        a=trim(a)
    return a


def gcd(a,b):
    while b:
        a,b=b,rem(a,b)
    return trim([t*pow(a[-1],-1,p) for t in a])


def irred(g):
    # If reducible, some irreducible divisor has degree d at most half deg g.
    # Every such factor occurs in X^(p^d)-X.
    y=[0,1]
    for _ in range((len(g)-1)//2):
        h=[1]
        for j in range(p):
            h=rem(product(h,y),g)
        y=h
        a=y+[0,0]
        a[1]-=1
        assert gcd(g,trim(a))==[1]


def main():
    K,F=seeds(p)
    L=base_L(K,F)
    mu=multipliers(p,K)
    assert prod(L[1:-1])%p==0
    assert prod(L[1:p-1])%p==2 and prod(mu[1:p-1])%p==1
    poly=trim([0,-3,-3])
    for f in [[11,9,1],[1,-1,-3,-6,1],[7,-10,4,-4,-5,4,5,1]]:
        irred(trim(f))
        poly=product(poly,f)
    for r in range(p):
        assert sum(c*pow(r,i,p) for i,c in enumerate(poly))%p==mu[r]
    print('mu (coefficients low to high)', poly)
    print('factor degrees 1,1,2,4,7 with roots 0 and -1')
    print('products for 1..21 mod 23: L=2 and mu=1')


if __name__=='__main__':
    main()
