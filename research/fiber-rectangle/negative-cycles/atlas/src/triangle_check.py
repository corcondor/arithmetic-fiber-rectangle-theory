"""Negative triangle degrees, shifted characteristic coefficients and residues.
Run from the unpacked archive. Python 3.10+, no external dependencies.
"""
from itertools import combinations
from math import comb, factorial, gcd, pi, sqrt, exp, log, prod
from collections import Counter
from random import Random
import sys
from parity_check import reduced, graph, ncv, counts, path, arms
if not __debug__:
    raise SystemExit("Run with assertions enabled")


def degrees(a):
    n = len(a)
    t = [0]*n
    for i,j,k in combinations(range(n),3):
        if ((a[i] >> j) ^ (a[j] >> k) ^ (a[k] >> i)) & 1:
            t[i]+=1
            t[j]+=1
            t[k]+=1
    return t


def even_graph(a):
    n = len(a)
    assert n%2
    s = sum((v.bit_count()%2) << i for i,v in enumerate(a))
    h = [(a[i] ^ s ^ (((1<<n)-1) if (s>>i)&1 else 0)) for i in range(n)]
    assert all(u.bit_count()%2==0 for u in h)
    return h


def shifted(a):
    # Newton identities for the actual matrix S+I.
    n=len(a)
    M=[[1-2*(v>>j&1) for j in range(n)] for v in a]
    P=[[int(i==j) for j in range(n)] for i in range(n)]
    s=[0]
    c=[1]
    for k in range(1,7):
        P=[[sum(x*y for x,y in zip(u,v)) for v in M] for u in P]
        s.append(sum(P[i][i] for i in range(n)))
        z=-sum(s[i]*c[k-i] for i in range(1,k+1))
        assert z%k==0
        c.append(z//k)
    return c[-1]


def base(n,b):
    # Set sum_v t_v^2=0 in the expansion, keeping sum_v t_v=3 b_3.
    T = comb(n-1,2)
    r = [0 if j<3 else comb(n,j)*factorial(j-1)//2-2*b[j] for j in range(7)]
    D0 = (r[3]**2-comb(n,3)-n*T*(T-1)+12*T*b[3])//2+2*r[4]
    c = [1,0,-comb(n,2),-2*r[3],-2*r[4]+3*comb(n,4),
         -2*r[5]+2*comb(n-3,2)*r[3],
         -2*r[6]+2*comb(n-4,2)*r[4]-15*comb(n,6)+4*D0]
    return sum((-1)**(6-i)*comb(n-i,6-i)*x for i,x in enumerate(c))


def recover(n,b):
    # n odd. All variables computed from b_3,...,b_7 only.
    assert n>=7 and n%2
    u=b[3]%2
    m=(b[3]-(n-2)*u)//2%2
    X,q=divmod(b[4]-(n-3)*b[3],4)
    Y,r=divmod(b[5]-(n-4)*b[4],4)
    W,s=divmod(b[7]-2*(n-6)*b[6]+(n-6)*(n-5)*b[5],16)
    assert q==r==s==0
    m3=(X+(1+u)*m)%2
    eps=(W+(1+u)*m3)%2
    a0=base(n,b)
    assert a0%8==0
    square=(a0//8-8*eps)%16
    e4=n*b[3]%4
    D,r=divmod(square-6*e4*b[3]+n*e4**2,4)
    assert r==0
    D%=4
    Z3=n*(e4-(n-3)*m-X-Y)%4
    e16=(b[3]+4*(D-Z3))*pow(n,-1,16)%16
    return eps,square,e4,D,Z3,e16


def paths5_and_cycles(a):
    # Count unoriented simple 3- and 5-edge paths, 3- and 5-cycles.
    P=[0]*6
    Z=[0]*6
    def step(start,v,seen,k):
        P[k]+=1
        if k==2 or k==4:
            if a[v]>>start&1:
                Z[k+1]+=1
        if k==5:
            return
        u=a[v]&~seen
        while u:
            r=u&-u
            step(start,r.bit_length()-1,seen|r,k+1)
            u-=r
    for i in range(len(a)):
        step(i,i,1<<i,0)
    return P[3]//2, P[5]//2, Z[3]//6, Z[5]//10


def verify(a,deep=True):
    n=len(a)
    t=degrees(a)
    b=ncv(a)
    square=sum(i*i for i in t)
    C=Counter(i%4 for i in t)
    assert sum(t)==3*b[3]
    c=shifted(a)
    assert c==base(n,b)-8*square and c%64==0
    if n%2:
        h=even_graph(a)
        assert degrees(h)==t
        d=[v.bit_count() for v in h]
        e=sum(d)//2
        eps,S,r,D,Z,E=recover(n,b)
        assert eps==c//64%2 and S==square%16 and r==e%4
        assert all((i-e-y*2)%4==0 for i,y in zip(t,(v//2 for v in d)))
        assert D==C[(r+2)%4]%4==sum((x//2)**2 for x in d)%4
        assert E==e%16
        if deep:
            p3,p5,z3,z5=paths5_and_cycles(h)
            assert (p5-p3-z5)%2==0 and z3%4==Z and (p3-e-z3)%2==0
            mu=counts(h)
            assert (mu[3]+e*mu[2]-p3)%2==0
            assert eps==(p5+(1+e)*mu[3])%2
    else:
        e=None
        assert all(x%2==0 for x in C.values())
        m1=C[1]+C[3]
        m2=sum(((b[3]-x-(n-3)*(x%2))//2)%2 for x in t)
        assert (m1-(n+1)*b[3]-(b[6]-(n-5)*b[5])//2)%8==0
        assert (m2-(b[5]-(n-4)*b[4])//4)%4==0
        assert (square-m1)%8==0
        if deep:
            for i,k in enumerate(t):
                h=[0 if i==j else v&~(1<<i) for j,v in enumerate(a)]
                p=counts(h)
                assert (p[1]-k)%2==0
                assert (b[3]-k-(n-3)*(k%2)-2*p[2])%4==0
    return b[3:],tuple(C[i] for i in range(4)),square,e,c,sorted(t)


def examples():
    def orig(k):
        return graph(8,[(0,4),(1,4),(0,5),(2,5),(1,6),(2,6),(k,6)])
    u,v=(verify(orig(k)) for k in (3,4))
    assert u[0]==v[0]==[26,110,336,840,1440,1264]
    assert [z[-1].count(7) for z in (u,v)]==[1,2]
    print("original pair",u,v)
    rows=[(8,1968255,201927),(8,738887,133247),(10,22034025031,2217093711),
          (9,105059527,5356103),(9,85203071,18902599),(8,328271,43591),
          (11,11555624197183,251270274111)]
    ds=[]
    for n,p,q in rows:
        u,v=verify(reduced(n,p)),verify(reduced(n,q))
        d=tuple(i-j for i,j in zip(u[1],v[1]))
        ds.append(d)
        print("row",n,p,q,"diff",d,"squares",u[2]-v[2],"E",u[3],v[3],
              "shifted diff",u[4]-v[4],"b",u[0])
        assert u[0]==v[0] and u[4]-v[4]==-8*(u[2]-v[2])
    assert ds[:5]==[(8,-8,0,0),(-4,0,4,0),(-2,-2,2,2),(4,0,-4,0),(0,4,0,-4)]
    assert abs(u[3]-v[3])==16
    f=path(0,6)+[(6,0),(0,7),(8,9)]
    g=arms(3,3,3)
    for n in (11,13):
        u,v=verify(graph(n,f)),verify(graph(n,g))
        assert u[0][:4]==v[0][:4]
        delta=[(u[0][4]-v[0][4])//16,(u[2]-v[2])//8,(u[3]-v[3])//8,(u[4]-v[4])//64]
        assert all(x%2 for x in delta)
        print("short",n,u,v,"normalized differences",delta)


def series(quick):
    rng=Random(241229)
    for n in (7,8,9,10,11,12,13):
        k=3 if quick else (132 if n<10 else 34 if n<12 else 8)
        for j in range(k):
            verify(graph(n,[e for e in combinations(range(n),2) if rng.randrange(2)]))
        print("additional",n,k)


if __name__=="__main__":
    quick="--quick" in sys.argv
    examples()
    series(quick)
    print("PASS")
