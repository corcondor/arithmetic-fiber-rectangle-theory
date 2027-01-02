"""Exact enumeration and high-precision checks for clipped.pdf. Python >=3.10."""
from itertools import combinations, permutations
from collections import Counter
from fractions import Fraction as F
from decimal import Decimal as D, getcontext
from math import comb, factorial
if not __debug__:
    raise RuntimeError("Enable assertions")
getcontext().prec=60
eps=D("1e-49")

def dec(x):
    x=F(x)
    return D(x.numerator)/D(x.denominator)

def log(x):
    assert x>0
    return dec(x).ln()

def bits(x):
    while x:
        b=x&-x
        yield b
        x^=b

def cycles(n):
    E={e:1<<j for j,e in enumerate(combinations(range(n),2))}
    A=[]
    for p in permutations(range(1,n)):
        if p[0]>p[-1]:
            continue
        x=(0,)+p
        A.append(sum(E[min(a,b),max(a,b)] for a,b in zip(x,x[1:]+(0,))))
    return len(E),A

def rank(a):
    piv={}
    for y in a[1:]:
        z=y^a[0]
        while z:
            j=z.bit_length()-1
            if j not in piv:
                piv[j]=z
                break
            z^=piv[j]
    return len(piv)

def census(n):
    N,tours=cycles(n)
    size=len(tours)
    assert size==factorial(n-1)//2
    H=[0]*(1<<N)
    groups=Counter()
    for g in range(1<<N):
        h=sum((t&g)==t for t in tours)
        H[g]=h
        if not h: continue
        Ts=[t for t in tours if t&g==t]
        a=rank(Ts)
        U=0;J=g
        for t in Ts: U|=t;J&=t
        j=J.bit_count()
        assert 1+a<=h<=2**a
        assert h<=comb(U.bit_count()-j,n-j)
        assert n-j<=2*(U.bit_count()-n)
        # Every present edge is tested by deleting it. Check the same number
        # via its incidence across the tours. Zero remaining witnesses excluded.
        ks=tuple(sorted(H[g^e] for e in bits(g) if 0<H[g^e]<h))
        assert ks==tuple(sorted(h-sum(bool(t&e) for t in Ts) for e in bits(U^J)))
        assert sum(h-k for k in ks)==h*(n-j)
        groups[g.bit_count(),h,j,a,ks]+=1
    C=tours[0]
    chords=list(bits(((1<<N)-1)^C))
    planted=Counter()
    faces=Counter()
    for g in range(1<<N):
        if g&C!=C: continue
        k=g.bit_count()-n
        h=H[g]
        planted[k,h]+=1
        for e in chords:
            if e&g: faces[k,h,H[g^e]]+=1
    return N,size,groups,planted,faces

def finite(n):
    N,s,G,Q,pairs=census(n)
    hist=Counter()
    for (m,h,j,a,ks),num in G.items():hist[m-n,h]+=num*h
    assert hist==Counter({k:v*s for k,v in Q.items()})
    tests=0;digits=0
    for pa,pb in ((1,5),(1,2),(4,5)):
        # Clear all product denominators at once in the ordinary graph law.
        w=[pa**m*(pb-pa)**(N-m) for m in range(N+1)]
        B=sum(num*w[m] for (m,h,j,a,ks),num in G.items())
        T=sum(num*w[m]*h for (m,h,j,a,ks),num in G.items())
        assert T==s*pb**(N-n)*pa**n
        beta=F(B,T)
        assert beta==sum(F(num*w[k+n],pa**n*pb**(N-n)*h) for (k,h),num in Q.items())
        L=-log(beta)
        # Check the derivative formula through pivotal edges.
        common=sum(num*w[m]*j for (m,h,j,a,ks),num in G.items())
        edge=sum(num*w[m]*m for (m,h,j,a,ks),num in G.items())
        assert pb*edge==N*pa*B+(pb-pa)*common
        # Signed probabilities computed from the rank distribution.
        both=sum(F(num*w[m],B)*(1-F(1,1<<a)) for (m,h,j,a,ks),num in G.items())
        active=sum(num*w[m]*len(ks) for (m,h,j,a,ks),num in G.items())
        assert L<=log(1+ D(1).exp())*dec(F(active,B))+eps
        assert both>=sum(F(num*w[m],B)*(1-F(1,h)) for (m,h,j,a,ks),num in G.items())
        for K in sorted({1,2,3,4,5,6,7,8,10,13,s//2,s-1,s,F(3,2)}):
            if not 1<=K<=s: continue
            M=t=top=loss=F(0)
            logs=D(0)
            for (m,h,j,a,ks),num in G.items():
                prob=F(num*w[m],B)
                M+=prob*min(h,K)
                if h<=K:continue
                t+=prob
                logs+=dec(prob*K)*log(F(h,K))
                top+=prob*K*(n-j)
                loss+=prob*sum(min(k,K)-F(k*K,h) for k in ks)
            # Product-space values obtained independently from a fixed cycle.
            Ef=F(0);Eflog=D(0);expr=F(0);ent_face=D(0)
            def f(h):return min(F(1),F(K,h))
            for (k,h),num in Q.items():
                r=F(num*w[k+n],pa**n*pb**(N-n))
                Ef+=r*f(h)
                Eflog+=dec(r*f(h))*log(f(h))
            for (k,h,a),num in pairs.items():
                v=F(num*w[k+n],pa**n*pb**(N-n))
                lo=f(a);hi=f(h)
                expr+=v*(lo-hi)
                av=(lo*(pb-pa)+hi*pa)/pb
                ent_face+=dec(v)*(dec(hi)*log(hi/av)+dec(F(pb-pa,pa)*lo)*log(lo/av))
            assert Ef==beta*M and expr==beta*loss
            ent=Eflog-dec(Ef)*log(Ef)
            assert abs(ent-dec(beta)*(dec(M)*(L-log(M))-logs))<eps
            assert -eps<=ent<=ent_face+eps and ent_face<=dec(expr)+eps
            assert 0<=loss<=top<=K*t*n
            A=L-log(M)
            y=K*t/M
            if y:
                assert A<=dec(y)*(n+A-log(y))+eps
                assert (A-1)*(1-dec(y))<=n*dec(y)+eps
                tests+=1
                if A>1:digits+=1
            else:assert abs(A)<eps
        if n==6:
            print(f"K6 p={pa}/{pb} beta={beta} both={both} noncommon={F(n*B-common,B)}")
    print("order",n,"Hamiltonian hosts",sum(G.values()),"planted",sum(Q.values()),
          "threshold tests",tests,"positive simple bounds",digits)

def clip(a,m):
    # a>0. Exact rational coefficients of the lower comparison tail.
    q=F(1)
    result=[q]
    for k in range(1,m+1):
        q=q*(k-1+a)/k
        result.append(q)
    return result


def expo(x):
    # Lower and upper bounds by Taylor's theorem and a geometric tail.
    assert 0<=x<=11
    term=s=F(1)
    for j in range(1,70):
        term*=x/j
        s+=term
    return s,s+term*x/70/(1-x/71)

def log_lo(x):
    assert x>=1
    u=(x-1)/(x+1)
    return 2*sum(u**(2*i+1)/(2*i+1) for i in range(48))

def down(x,unit=10**13):
    return F((x*unit)//1,unit)

def up(x,unit=10**13):
    return -down(-x,unit)

def lower_rate(c,x):
    # Use F''(x) <= -1/c and the tangent with quadratic error.
    a,b=expo(x)
    a=down(a); b=up(b)
    # log(exp x - 1 - x) = x - log(exp x/(exp x - 1 - x)).
    residual=max(abs(1+x/(z-1-x)-x/c) for z in (a,b))
    z=x-log_lo(b/(b-1-x))-x*x/(2*c)+c*residual**2/2
    return down(log_lo(c)-1+c/2-z,10**9)

def peel(c,r=10):
    x=F(1)
    for _ in range(r):
        _,z=expo(c*x*(2-x))
        x=up(1-1/z)
    return up(x*x,10**9)

def limits():
    # Each saddle point is merely a rational test point. No numerical optimizer
    # or computed root is used in the proof.
    for par,b in [(F(3,2),2114),(F(2),2551),(F(5,2),2976),(F(3),3399),
                  (F(4),4260),(F(6),6085),(F(10),10005)]:
        L=lower_rate(par,F(b,1000))
        a=peel(par)
        eta=down(L/(a+L),10**5)
        assert 0<eta<1
        t=clip(eta,256)
        assert sum(t[:256])==256*t[256]/eta
        r=sum(t[1<<i]/(2<<i) for i in range(9))
        one=L/(F(1)+par/2)/F(1314,1000)
        assert 1+expo(F(1))[1]<expo(F(1314,1000))[0]
        print("c",par,"x",F(b,1000),"L",int(L*10**9),"a",int(a*10**9),
              "eta",int(eta*10**5),"mixed",(10**6*r)//1,
              "one",(10**6*one)//1,"above256",(10**6*t[256])//1)
    print("Units: L,a in 1e-9, eta in 1e-5, mixed,one,above256 in 1e-6")

def sign_profiles():
    N,T=cycles(5)
    profiles=[[F(1,2) if e in (0,1,2,3) else F(0) for e in range(N)],
              [F((3*e+1)%11,25) for e in range(N)],
              [F(1,19) for _ in range(N)]]
    counts=0
    for g in range(1<<N):
        tours=[t for t in T if t&g==t]
        if not tours: continue
        W={0}
        for t in tours:
            W.update([z^t^tours[0] for z in W])
        act=sum(1<<j for j in range(N) if any(z>>j&1 for z in W))
        cls=Counter(sum(1<<i for i,t in enumerate(tours) if (t^tours[0])>>j&1)
                    for j in range(N))
        cls.pop(0,None)
        assert sum(cls.values())==act.bit_count()
        # With weights one, compare the second perturbation coefficient
        # with the variance of a diagonal observable on all difference words.
        val=[g.bit_count()-2*w.bit_count() for w in W]
        av=F(sum(val),len(val))
        assert av==g.bit_count()-act.bit_count()
        assert sum((x-av)**2 for x in val)==len(W)*sum(u*u for u in cls.values())
        for R in profiles:
            # Expand all signs with integer weights, independent of the character test.
            den=2*25*19
            coeff={0:1}
            for j in range(N):
                if g>>j&1:
                    p=int(den*R[j])
                    coeff={b|(i<<j):m*v for b,m in coeff.items()
                           for i,v in ((0,den-p),(1,p)) if v}
            same=sum(v for b,v in coeff.items() if len({(t&b).bit_count()%2 for t in tours})==1)
            z=F(0)
            for w in W:
                q=F(1)
                for x in bits(w):
                    q*=1-2*R[x.bit_length()-1]
                z+=q
            assert F(same,sum(coeff.values()))==z/len(W)
            y=sum(R[j] for j in range(N) if act>>j&1)
            p2=sum(R[i]*R[j] for i in range(N) for j in range(N)
                   if i!=j and act>>i&1 and act>>j&1)
            assert y-p2<=1-z/len(W)<=y
            counts+=1
    print("Sign profiles and perturbation coefficients checked",counts)

if __name__=='__main__':
    for n in range(3,7):
        finite(n)
    sign_profiles()
    limits()
