"""Independent integer and rational checks for Sections 28.4FP--GC.

The finite tests below do not certify an asymptotic bound.  They check
the changes of variables, boundary cases and claimed exponent arithmetic.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product, combinations
from math import gcd, lcm, prod
from random import Random

if not __debug__:
    raise RuntimeError("run without -O")


def squares(x):
    return sum(t*t for t in x)


def dot(x,y):
    return sum(i*j for i,j in zip(x,y))


def diff(x,y):
    return tuple(i-j for i,j in zip(x,y))


def omega(x,y):
    return dot(x[:2],y[2:])-dot(x[2:],y[:2])


def exponents():
    xi, h, w = F(1,16), F(17,32), F(-17,32)
    r = h-1
    assert r == w+xi == -1-w
    off = max(3+F(27,5)*h,4+3*h,5+h)
    assert off == F(939,160)
    plane, line = -2*r, -w+3*(r-w)
    assert (plane,line) == (F(15,16),F(23,32))
    losses = [7-xi, 6+plane, (7+off+plane)/2, 7-(1-line)/4,
              1+(5+7-F(1,8))/2, 1+5+F(13,16)]
    assert max(losses)==7-xi
    assert losses[2]==F(2209,320)
    # L,K dyadic sizes expressed as powers of H.  Verify all relevant
    # linear cells of the two-parameter estimate on a rational grid.
    pts=0
    for i in range(-40,81):
        L=F(i,40)
        for j in range(81):
            K=F(j,40)
            R=min(1,max(0,2-L))
            J=max(0,1-L,K-L)
            delta=1+K-J
            cost=L+R+min(0,max(L,1)-K)+J
            det=2*K+2+2*(delta-L)
            assert cost<=2 and det<=8 and delta>=-1
            pts+=1
    print("loss exponents",*[str(q) for q in losses],"grid",pts,flush=True)


def sizes(n):
    full=Counter((squares(x),prod(x)) for x in product(range(-n,n+1),repeat=3)
                 if any(x))
    sub=Counter((a*a+b*b+c*c,a*b*c) for a in range(1,n+1)
                for b,c in product(range(-a,a+1),repeat=2))
    assert full.keys()==sub.keys()
    assert all(sub[i]<=full[i]<=24*sub[i] for i in sub)
    def freq(d):
        ans=Counter()
        for (a,b),p in d.items():
            for (c,e),q in d.items():
                if abs(a-c)<=3*n:
                    ans[a-c,b-e]+=p*q
        return ans
    x,y=freq(full),freq(sub)
    assert x.keys()==y.keys()
    assert all(y[i]<=x[i]<=24**2*y[i] for i in x)
    print("largest first",n, sum(full.values()), sum(sub.values()),
          len(x),squares(x.values()),squares(y.values()),flush=True)


def flat_checks(seed,steps):
    # A four-dimensional bounded cloud, ordinary coordinates in a
    # symplectic orthonormal basis. Project using integer multiples.
    rng=Random(seed)
    pts=list(product(range(-1,2),repeat=4))
    a=[(5*x[0]*x[1]+3*x[2]**2+j)%7-3 for j,x in enumerate(pts)]
    w=1
    found=Counter()
    for eps in (1,2,3):
        near=[{j for j,y in enumerate(pts) if abs(a[i]-a[j]+2*omega(x,y))<=eps}
              for i,x in enumerate(pts)]
        for i in range(steps):
            first=rng.randrange(len(pts))
            if len(near[first])<4:
                continue
            inds=rng.sample(sorted(near[first]),4)
            anchor=pts[inds[0]]
            U={j:diff(pts[j],anchor) for j in inds[1:]}
            # A greedy maximum at each of the three stages satisfies
            # all the inequalities used in the ordered selection.
            keys=[]
            orth=[]
            for j in range(3):
                u=max(U,key=lambda v:squares(U[v]))
                v=U.pop(u)
                keys.append(u)
                if not squares(v):
                    break
                orth.append(v)
                for k,z in U.items():
                    assert abs(dot(v,z))<=squares(v)
                    U[k]=tuple(squares(v)*c-dot(v,z)*b for b,c in zip(v,z))
            if len(orth)<3:
                found["dependent"]+=1
                continue
            assert not any(dot(u,v) for u,v in combinations(orth,2))
            raw=[diff(pts[k],anchor) for k in keys]
            norms=[F(dot(u,e)**2,squares(e)) for u,e in zip(raw,orth)]
            if min(norms)<=w*w:
                found["small"]+=1
                continue
            found["independent"]+=1
            common=set.intersection(*(near[j] for j in inds))
            assert first in common
            test=pts[min(common)]
            for j in common:
                d=diff(pts[j],test)
                assert all(abs(omega(d,u))<=2*eps for u in raw)
                dist=sum(F(omega(d,e)**2,squares(e)) for e in orth)
                # Successive bounds 2,4,8 after the orthogonalizations.
                assert 0<=dist<=84*eps**2/w**2
                assert dist<=squares(d)
                found["projected"]+=1
    assert found["dependent"] and found["independent"]
    print("four common neighbours",*sorted(found.items()),flush=True)


def tiles(n,width):
    # Independent bins with the extra restriction on L_y/u.
    stats=Counter()
    points=[]
    for a,b,c,d in product(range(n+1),repeat=4):
        x,y=a*a-b*b,c*c-d*d
        if x*y:
            points.append(((a,b,c,d),x,x-y,a*a-c*c))
    for s in (-3,-2,-1,1,2,3):
        for t in (-6,-4,-3,-1,1,2,3,4,6):
            bins=defaultdict(list)
            for y,d,L,w in points:
                u=L-2*s*t
                if not u:
                    stats["pole"]+=1
                    continue
                T=t*(d-L)-s*w
                key=L,T%(2*abs(u)),(d*u+2*s*T)//(width*u),T//(width*u)
                bins[key].append((y,d,w))
            for (L,_,_,_),lst in bins.items():
                u=L-2*s*t
                for (y,d,w),(z,e,v) in combinations(lst,2):
                    D,W=d-e,w-v
                    q,r=divmod(t*D-s*W,u)
                    assert r==q%2==0 and abs(q)<width and abs(D+2*s*q)<width
                    assert (D+2*s*q)*u==L*D-2*s*s*W
                    assert (2*t*q-W)*u==2*t*t*D-L*W
                    if D==0 or D==2*s*s:
                        stats["fixed"]+=1
                    elif q==0:
                        diffs=tuple(i*i-j*j for i,j in zip(y,z))
                        b=diffs[0]
                        assert W and diffs==(b,b-D,b-W,b-W-D)
                        assert diffs.count(0)<=2
                        stats["q0"]+=1
                    elif L*D==2*s*s*W:
                        assert D==-2*s*q
                        assert (2*s*s-D)*y[2]**2+D*y[3]**2-2*s*s*z[2]**2==(
                            2*s*s*(y[0]**2-z[0]**2)-D*d)
                        stats["first"]+=1
                    elif L*W==2*t*t*D:
                        assert L!=0 and (2*t*t*D)%L==0
                        stats["second"]+=1
                    else:
                        assert (L*D-2*s*s*W)%u == (2*t*t*D-L*W)%u == 0
                        stats["distinct"]+=1
    print("blocks",n,width,*sorted(stats.items()),flush=True)
    return stats


def det(rows):
    if len(rows)==1:
        return rows[0][0]
    return sum((-1)**i*v*det([r[:i]+r[i+1:] for r in rows[1:]])
               for i,v in enumerate(rows[0]))


def interpolate(rows):
    # A separate Cramer's rule calculation, including ranks one and two.
    for k in (3,2,1):
        for cols in combinations(range(3),k):
            if 0 not in cols:
                continue
            for piv in combinations(rows,k):
                basis=[[row[j] for j in cols] for row in piv]
                denom=det(basis)
                if not denom:
                    continue
                sol=[F(0)]*3
                for j,c in enumerate(cols):
                    v=[r[:j]+[piv[i][-1]]+r[j+1:] for i,r in enumerate(basis)]
                    sol[c]=F(det(v),denom)
                assert all(dot(sol,row)==row[-1] for row in rows)
                return k,sol
    raise AssertionError("no pivot")


def divisors(L,D,W,s,t,q,sol):
    a,b,c=sol
    Q=lcm(*(x.denominator for x in sol))
    X,Y,Z=[int(x*Q) for x in sol]
    A,B=Q*D-L*X,-Q*W-L*Y
    u=L-2*s*t
    assert q*u==t*D-s*W and q*Q==X*t+Y*s+Z*s*s*t
    assert A*t+B*s+2*X*s*t*t+(2*Y-L*Z)*s*s*t+2*Z*s**3*t*t==0
    assert L*D!=2*s*s*W and L*W!=2*t*t*D and q
    assert (L*D-2*s*s*W)%u==(2*t*t*D-L*W)%u==0
    if A and not B:
        assert A%s==0
        return "s"
    if B and not A:
        assert B%t==0
        return "t"
    if A==B==0:
        assert X!=0
        if 2*Y==L*Z:
            assert X+Z*s*s==0 and Z
            return "quadratic"
        A,B=2*X,2*Y-L*Z
        state="ratio2"
    else:
        state="ratio"
    g=gcd(s,t)
    h,k=s//g,t//g
    assert A%h==0 and B%k==0
    assert L*(k*D-h*W)!=0 and (L*(k*D-h*W))%u==0
    return state


def interpolation():
    # At the largest scale K=H^2/2. The product interval has width H^2.
    H=256
    n=H**9
    K=H**2//2
    L=n*H
    D=-24
    W=-(L//K-12)*L-44*K
    v=2*K
    rows=[]
    M=L-2*v
    mm=Counter()
    for s in (1,2,3):
        t=K
        q,r=divmod(t*D-s*W,L-2*s*t)
        assert r==q%2==0 and abs(q)<n and abs(D+2*s*q)<n
        assert abs(s*t-v)<=H**2//2
        rows.append((t,s,t*s*s,q))
    for size in range(1,4):
        for group in combinations(rows,size):
            rank,sol=interpolate(group)
            assert rank==size
            for t,s,h,q in group:
                mm[rank,divisors(L,D,W,s,t,q,sol)]+=1
    tested=0
    for s in range(-12,13):
        if not s:continue
        for t in range(K,K+101):
            u=L-2*s*t
            q=F(t*D-s*W,u)
            factor=F(L*D-2*s*s*W,L)
            approx=-F(s*W,L)+factor*t/M
            assert q-approx==factor*t*2*(s*t-v)/(M*u)
            assert D+2*s*q==F(L*D-2*s*s*W,u)
            tested+=1
    # Exercise all cases even when Cramer's rule gives different
    # coefficients on a deficient set.  Each listed fit has q!=0.
    L,D,W=80,14,30
    s,t=6,4
    u=L-2*s*t
    q=F(t*D-s*W,u)
    L,D,W,q=L,D*u,W*u,int(q*u)
    a,b=F(D,L),-F(W,L)
    for x,y in ((0,0),(a,1),(1,b),(a,b)):
        z=F(q-x*t-y*s,s*s*t)
        mm[0,divisors(L,D,W,s,t,q,(x,y,z))]+=1
    # Also test the root alpha+gamma*s^2=0.
    # It requires W=D*L/(2s^2), the excluded first resonance.
    # Thus this last branch is actually empty off the exceptional set.
    assert {key[1] for key in mm}>={"s","t","ratio","ratio2"}
    assert a+b*F(2*s*s,L)!=0
    print("moving centre",tested,"interpolations",*sorted(mm.items()),flush=True)


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("--quick",action="store_true")
    brief=ap.parse_args().quick
    exponents()
    interpolation()
    for n in ([3] if brief else [1,2,3,4,5,6,8,10]):
        sizes(n)
    checks=tiles(4 if brief else 5,9)
    if not brief:
        checks+=tiles(6,14)
        assert all(checks[x] for x in ("pole","fixed","first","second","q0","distinct"))
    flat_checks(100,100 if brief else 900)
    print("PASS",flush=True)
