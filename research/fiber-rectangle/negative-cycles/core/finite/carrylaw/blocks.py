"""Pairing, affine expansions and completion for the local theorem."""
from census import jet, JETS, val
from cmath import exp, pi
from math import sqrt, cos, comb, prod
from collections import Counter

def e(a):
    return exp(2j*pi*a)

def slope(x):
    # S(x)=x-x^2(x+1)R_0(x), s(x)=2S(x)-x.
    R=sum(c*x**i for i,c in enumerate(JETS[:24]))
    Rp=sum(i*c*x**(i-1) for i,c in enumerate(JETS[:24]) if i)
    return 1-2*((3*x*x+2*x)*R+x*x*(x+1)*Rp)

def value(x):
    return 2*jet(x)-x

def affine(k,n):
    N=1<<n
    T=1<<k
    assert k>=n
    slopes=Counter()
    for u in range(T):
        A=slope(u)
        assert A%8==1
        slopes[A%N]+=1
        v=value(u)>>k
        w=(value(u)+u-1)>>k
        for x in range(N):
            m=u+x*T
            y=value(m)
            assert (y>>k)%N==(v+A*x)%N
            assert ((y+m-1)>>k)%N==(w+(A+1)*x)%N
    print("high affine expansion k,n",k,n,"points",T*N,"distinct slopes",len(slopes))

def carry(L):
    n=1<<L
    b=Counter()
    for m in range(1,n+1):
        s=value(m)
        r=m-1
        exact=r.bit_count()+(s%(1<<60)).bit_count()-((s+r)%(1<<60)).bit_count()
        y=(s%n).bit_count()-((s+r)%n).bit_count()
        c=int(s%n+r>=n)
        trunc=r.bit_count()+y-c
        extra=exact-trunc
        assert extra>=0
        b[extra]+=1
        for K in range(1,L+1):
            t=1<<(L+K)
            if extra<K:
                assert (s%t).bit_count()-((s+r)%t).bit_count()==exact-r.bit_count()
            else:
                assert s%t>=t-n
    print("end carry identity",n,"maximum extra",max(b))

def check_slope(n):
    f=[0,0]+[c//4 for c in JETS[:32]]
    f=[x+y for x,y in zip(f+[0],[0]+f)]
    p=[c*i for i,c in enumerate(f)][1:]
    H=[c*comb(i,2) for i,c in enumerate(f)][2:]
    def at(P,m):
        return sum(x*m**i for i,x in enumerate(P))
    a=[at(p,x) for x in range(1<<n)]
    h=[at(H,x) for x in range(1<<n)]
    tested=0
    for l in range(1,n-1):
        for x in range(len(a)):
            if val(h[x])>=l:
                continue
            for y in range(x+(2<<l),len(a),2<<l):
                assert val(a[y]-a[x])==1+val(h[x])+val(y-x)
                tested+=1
    print("divided differences",tested)

def fourier(n):
    N=1<<n
    for theta in (0,1/43,2/9,1/4,11/31,1/2):
        g=[e(theta*x.bit_count()) for x in range(N)]
        G=[sum(a*e(-x*t/N) for x,a in enumerate(g))/N for t in range(N)]
        F=[abs(a) for a in G]
        for l in range(n+1):
            for a in range(1<<l):
                u=prod(cos(pi*(theta-a/(1<<j))) for j in range(1,l+1))
                assert abs(u*u-sum(f*f for f in F[a::1<<l]))<1e-10
        for u in (0,1,3,7):
            A=slope(u)%N
            v=(value(u)>>n)%N
            w=((value(u)+u-1)>>n)%N
            for b in range(N):
                direct=sum(g[(A*x+v)%N]*g[((A+1)*x+w)%N].conjugate()*
                           e(-b*x/N) for x in range(N))/N
                total=0
                weight=0
                small=0
                l=n//2
                for z in range(N):
                    t=((b-(A+1)*z)*pow(A,-1,N))%N
                    total+=G[t]*G[-z%N].conjugate()*e((v*t+w*z)/N)
                    wt=F[t]*F[-z%N]
                    weight+=wt
                    if (t+z)%(1<<l)==0:
                        small+=wt
                assert abs(direct-total)<1e-10 and abs(total)<=weight+1e-10
                assert small<=sqrt(2)*sum(f*f for f in F[-b%(1<<l)::1<<l])+1e-10
    print("complex transform and resonance",n,6*4*N,"checks within 1e-10")

def completion(n):
    M=1<<n
    tests=0
    for d in (1,3,6,7):
        for h in range(d):
            for J,V in ((3,1),(10,7),(15,13)):
                assert J+V<=M
                w=[sum(0<=i-z<J for z in range(V))/V for i in range(M)]
                F=[sum(w[t]*e((h/d-b/M)*t) for t in range(M))/M for b in range(M)]
                assert sum(map(abs,F))<=sqrt(J/V)+1e-10
                tests+=1
    print("smoothed intervals",tests,"within 1e-10")

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    affine(8,8)
    affine(11,7)
    carry(14)
    check_slope(10)
    fourier(7)
    completion(6)
    print("all block checks passed")
