"""A moving third point: ordinary period and divided-power j recovery.

Python 3.10+. No floating point. The Lie check uses the earlier grid
algorithm and does not use a symbolic expansion of the new measurements.
"""
from math import comb, factorial
from pathlib import Path
from random import Random
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'rectangleperiods'))
from check import grid


def mul(a,b):
    return [sum(a[i]*b[j-i] for i in range(j+1)) for j in range(len(a))]


def inv(a):
    assert a[0]==1
    b=[1]
    for j in range(1,len(a)):
        b.append(-sum(a[i]*b[j-i] for i in range(1,j+1)))
    return b


def shift(a,n):
    return ([0]*n+a)[:len(a)]


def subs(a,c):
    return [0 if i%2 else a[i//2]*c**(i//2) for i in range(len(a))]


def power(a,n):
    v=[1]+[0]*(len(a)-1)
    for _ in range(n):
        v=mul(a,v)
    return v


def plain_period(f):
    g=mul(subs(f,16),inv(f))
    v=[1]+[0]*(len(f)-1)
    ans=[0]*len(f)
    for k in range(1,len(f)+1):
        v=mul(v,g)
        for j in range(len(v)-k+1):
            ans[k+j-1]+=(comb(2*k,k)//2)**2*v[j]
    return ans


def plain_j(f,c=2):
    # Direct Legendre formula, including removal of the leading pole.
    g=mul(subs(f,c),inv(f))
    lam=[c*h for h in shift(g,1)]
    u=[-h for h in lam]
    u[0]=1
    b=[x+y for x,y in zip(u,mul(lam,lam))]
    return mul(power(b,3),power(inv(mul(g,u)),2))


def recover_period(y,mod):
    # Revert the universal one-variable series; only ring operations.
    n=len(y)-1
    g=[1]
    powers=[[0]*(n+1) for _ in range(n+2)]
    for k in range(1,n+2):
        powers[k][0]=1
    for j in range(1,n+1):
        g.append((y[j]-sum((comb(2*k,k)//2)**2*powers[k][j+1-k]
                           for k in range(2,j+2)))%mod)
        powers[1][j]=g[j]
        for k in range(2,n+2-j):
            powers[k][j]=sum(g[i]*powers[k-1][j-i] for i in range(j+1))%mod
    a=[1]
    for j in range(1,n+1):
        a.append(((0 if j%2 else a[j//2]*16**(j//2))
                  -sum(g[i]*a[j-i] for i in range(1,j+1)))%mod)
    return a


def from_j(y,mod):
    """Input x_j = j!/2 times the coefficient after removal of the pole.
    Output j!*f_{j+1}. Work entirely mod 'mod', also when it is even.
    """
    W,Z,H,H2=[1],[1],[1],[1]
    # Z=W^2, H=(Z-t^2)^(-1); all stored in divided powers.
    A=[1]
    for j in range(1,len(y)):
        h=sum(comb(j,i)*W[i]*W[j-i] for i in range(1,(j+1)//2))
        if j%2==0:
            h+=comb(j-1,j//2-1)*W[j//2]**2
        h+=11*(j==2)
        if j>=4:
            h+=24*24*comb(j,4)*H[j-4]
        if j>=6:
            h+=32*720*comb(j,6)*H2[j-6]
        W.append((y[j]-h)%mod)
        Z.append((2*W[j]+sum(comb(j,i)*W[i]*W[j-i] for i in range(1,j)))%mod)
        H.append((-sum(comb(j,i)*(Z[i]-2*(i==2))*H[j-i] for i in range(1,j+1)))%mod)
        H2.append(sum(comb(j,i)*H[i]*H[j-i] for i in range(j+1))%mod)
        A.append(sum(comb(j,2*i)*factorial(2*i)//factorial(i)*2**i*A[i]*
                     (W[j-2*i]+(j-2*i==1)) for i in range(j//2+1))%mod)
    return A


def encode_j(f):
    k=plain_j(f)
    assert k[0]==1 and k[1]%2==0
    return [0]+[factorial(i)*v//2 for i,v in enumerate(k) if i]


def catalan(n):
    return [comb(2*j,j)//(j+1) for j in range(n+1)]

def run():
    rng=Random(1728)
    cases=0
    for n in (5,9,17,33):
        for i in range(10):
            f=[1]+[rng.randrange(-10000,10001) for _ in range(n)]
            if i==0:
                f=catalan(n)
            y,x=plain_period(f),encode_j(f)
            for m in (2,3,4,6,7,8,9,11,49,105,2**40,2**12*3**6*7**4,10**47+1):
                assert recover_period([a%m for a in y],m)==[a%m for a in f]
                assert from_j([a%m for a in x],m)==[factorial(j)*a%m
                                                   for j,a in enumerate(f)]
                cases+=1
    print("Pairs of modular jet round-trips:",cases)
    # Arbitrary DP inputs, including data not given by ordinary integral f.
    from fractions import Fraction
    for n in range(1,18):
        a=[1]+[rng.randrange(-500,501) for j in range(n)]
        k=plain_j([Fraction(v,factorial(j)) for j,v in enumerate(a)])
        x=[0]+[u*factorial(j)/2 for j,u in enumerate(k) if j]
        assert all(int(v)==v for v in x)
        assert from_j(x,2**16)==[t%2**16 for t in a]
    print("General divided-power inputs: 17")
    base=catalan(15)
    print("Catalan period code:",*plain_period(base)[:11])
    print("Normalized j (c=2):",*plain_j(base)[:11])
    print("Divided j code:",*encode_j(base)[:11])
    from sympy.polys.rings import ring
    from sympy import ZZ
    R,t=ring('t',ZZ)
    count=0
    for b,c,h in ((2,5,14),(2,4,12),(2,6,16),(-5,9,7),(17,-31,-8),(0,2,-2)):
        f=[1,1,b,c,h,5]
        y=plain_period(f)
        k=plain_j(f)
        assert (b,c)==(99-y[2],1223-16*b-y[3])
        assert 2*b==k[2]-7 and 2*c==k[3]+4
        pts=[sum(a*i**(j+1)*t**j for j,a in enumerate(f)) for i in range(6)]
        l3=grid(3,5,3,pts).get((2,),0)
        l5=grid(3,5,5,pts).get((4,),0)
        assert l3==576*(100-y[2])==288*(k[2]-5)
        assert l5==3079296*k[2]**2-37884672*k[2]-5474304*k[3]+112482432
        count+=1
    print("Independent checks of the two Lie identities:",count)
    # Two lattices invisible in the old j_2 measurement mod 7^q.
    for q in range(1,7):
        changed=[x+(base[i-3]*7**(q-1) if i>=3 else 0) for i,x in enumerate(base)]
        def old(f):
            g=mul([x*2**j for j,x in enumerate(f)],inv(f))
            v=[-2*x for x in g]
            v[0]+=1
            u=[x+y for x,y in zip(v,mul(g,[4*x for x in g]))]
            return mul(power(u,3),power(inv(mul([-x for x in v],g)),2))
        assert all((x-y)%7**q==0 for x,y in zip(old(base),old(changed)))
        assert plain_period(changed)[3]-plain_period(base)[3]==-7**(q-1)
        assert plain_j(changed)[3]-plain_j(base)[3]==2*7**(q-1)
        print("q",q,"old congruent to order",len(base)-1,"new first difference",
              plain_period(changed)[3]-plain_period(base)[3])
    print("PASS")


if __name__=='__main__':
    run()
