"""Contact orders of branches of the time equation. Standard library only.

Original questions by Yuta Shibahara (corcondor). Joint work with AI.
Coefficients in all lists are in ascending order. Assertions are part of the check.
"""
from math import comb, isqrt


def trim(g):
    while g and not g[-1]:
        g.pop()
    return g


def mul(a,b,p):
    if not a or not b:
        return []
    v=[0]*(len(a)+len(b)-1)
    for i,c in enumerate(a):
        for j,d in enumerate(b):
            v[i+j]+=c*d
    return trim([c%p for c in v])


def rem(a,b,p):
    a=a[:]
    inv=pow(b[-1],-1,p)
    while len(a)>=len(b):
        c=a[-1]*inv
        for j,u in enumerate(reversed(b),1):
            a[-j]=(a[-j]-c*u)%p
        trim(a)
    return a


def gcd(a,b,p):
    while b:
        a,b=b,rem(a,b,p)
    return a


def derivative(f,p):
    return trim([i*c%p for i,c in enumerate(f)][1:])


def hasse(p):
    d=(p-1)//2
    def coeff(n):
        # i cubic factors, j linear, d-i-j constant factors.
        v=[0]*(d+1)
        for i in range(d+1):
            j=n-3*i
            if 0<=j<=d-i:
                v[d-i-j]=comb(d,i)*comb(d-i,j)*pow(4,i,p)*pow(-pow(3,-1,p),j,p)%p
        return trim(v)
    H=coeff(p-1)
    L=[c*pow(3,-1,p)%p for c in coeff(p-2)]
    assert len(H)-1==(p-1)//6
    assert len(gcd(H,derivative(H,p),p))==len(gcd(H,L,p))==1
    return H,L


def moments_to_poly(s,p):
    # If s[i]=sum x_j^i for j=1,...,r, recover the monic polynomial.
    b=[1]
    for j in range(1,len(s)):
        t=sum(b[j-i]*s[i] for i in range(1,j+1))
        b.append(-t*pow(j,-1,p)%p)
    return b[::-1]


def push(H,L,p):
    # Newton traces of multiplication by L in F_p[h]/(H).
    q=len(H)-1
    b=[c*pow(H[-1],-1,p)%p for c in H[::-1]]
    s=[q]
    for i in range(1,q):
        s.append((-i*b[i]-sum(b[j]*s[i-j] for j in range(1,i)))%p)
    w=[1]
    t=[q]
    for i in range(q):
        w=rem(mul(w,L,p),H,p)
        t.append(sum(x*y for x,y in zip(s,w))%p)
    return moments_to_poly(t,p)


def pairs(f,p):
    # Each root of multiplicity e contributes (e-1)+...+1.
    c=0
    while len(f)>1:
        f=gcd(f,derivative(f,p),p)
        c+=len(f)-1
    return c


def profile(p,show=False):
    assert p>=13 and all(p%i for i in range(2,isqrt(p)+1))
    H,L=hasse(p)
    q=len(H)-1
    eq=pairs(push(H,L,p),p)
    pm=pairs(push(H,mul(L,L,p),p),p)-eq
    assert 0<=pm and eq+pm<=comb(q,2)
    o=(p+1)//2
    contact=p*comb(q,2)+o*pm+(o+3)*eq
    different=q*(p+o-1)
    disc=different+2*contact
    order=q+disc
    assert order==q*(p*q+o)+(p+1)*pm+(p+7)*eq
    precision=o+3 if eq else (o if pm else 0)
    if show:
        print(p,q,eq,pm,precision,different,contact,disc,order)
    return order


def check():
    print('p poles equal opposite jet different contacts disc resultant')
    for p in [13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101]:
        v=profile(p,True)
        assert (p==41)==(v==1728)
    assert 31*5*5+5*16+10*38<1728
    assert 7*(7*43+22)>1728
    assert not any(6*(6*37+19)+38*i+44*j==1728
                   for i in range(16) for j in range(16-i))
    assert (6+1)*(12+1)*(18+1)==1728+1
    print('only p=41 has order 1728 among primes p>=13, using the two bounds')
    H,L=hasse(41)
    print('H',H,'lambda',L)
    assert H==[33,0,5,0,12,0,30]
    assert L==[0,39,0,2,0,15,0,25]
    # Write h=b*e with e^2=d, where e=1 or Omega and Omega^2=3.
    print('d b h^2 lambda/e lambda^2 c leading/e coefficient-square j')
    for d,b in [(1,16),(1,14),(3,13)]:
        p=41
        t=d*b*b%p
        assert sum(v*pow(t,i,p) for i,v in enumerate(H[::2]))%p==0
        l=b*sum(v*pow(t,i,p) for i,v in enumerate(L[1::2]))%p
        c=-3*d*l*l%p
        w=-2*c*l*pow(-3,21,p)%p
        j=1728*pow(1-729*t,-1,p)%p
        print(d,b,t,l,d*l*l%p,c,w,d*w*w%p,j)
        a,g={30:(37,10),7:(23,40),5:(4,14)}[c]
        assert (a*d*w*w+g)%p==0
    print('constant projective marks (p=41): 40 at 1722, 1 at 1723, 1 at 1728')


if __name__=='__main__':
    check()
