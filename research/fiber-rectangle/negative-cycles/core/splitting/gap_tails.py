"""Odd and even roots in the two field tails, using only exact operations.
Original idea by Yuta Shibahara. Joint research by Yuta Shibahara and AI.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import factorial
from collections import Counter
from flint import fmpq_poly as P, fmpq
from orbits import action, signed_space
from wells import table, charge_paths

t=P([0,1])
f=t**3-4*t**2-41*t+68
zero=P([])
def inv(a):
    d,b,c=a.xgcd(f)
    assert d==1 and (a*b)%f==1
    return b%f

def field_bound(a):
    assert a.degree()<=2
    return sum(abs(Q(int(x.p),int(x.q)))*9**j for j,x in enumerate(a.coeffs()))

def walsh_space(p,odd):
    maps=[action(p,key) for key in ("u","w","t")+(("dup",) if p==1 else ())]
    T=table(p)
    ids={}
    reps=[]
    for i in range(8192):
        if i in ids or i.bit_count()%2!=odd:continue
        ids[i]=len(reps)
        reps.append(i)
        G=[i]
        for j in G:
            for a in maps:
                if a[j] not in ids:
                    ids[a[j]]=ids[i]
                    G.append(a[j])
    R=[]
    for b in reps:
        c=Counter()
        for i,j in combinations(range(13),2):
            c[ids[b^(1<<i)^(1<<j)]]+=T[i][j]
        R.append([(i,z) for i,z in c.items() if z])
    assert sum(Counter(ids.values()).values())==4096
    D=[2*(b.bit_count()-odd) for b in reps]
    return reps,R,D

def odd_series(p,m):
    reps,R,D=walsh_space(p,1)
    T=table(p)
    n=len(D)
    indices=[j for j in range(n) if not D[j]]
    j0=reps.index(1)
    J=[j for j in indices if j!=j0]
    C={i:sum(T[j][reps[i].bit_length()-1] for j in range(4)) for i in J}
    counts=Counter(sum(T[i][j] for i in range(4)) for j in range(4,13))
    assert len(set(C.values()))==len(J)==len(counts)
    ire=inv(t+1)
    y=9-4*t-t*t
    u=t+1
    v=[P([]) for _ in R]
    v[j0]=u
    for j in J:v[j]=y+C[j]
    V=[v]
    L=[P([11]),t]
    # Gauge: higher coefficients of the C coordinate vanish.
    # Solve rho*x + 3*x + z + u*l = a
    #       (rho-8)*z + y*l = b, -x + l = c.
    det=((t-8)*(t+3+u)-y)%f
    idet=inv(det)
    for k in range(1,m+1):
        v=[P([]) for _ in R]
        for i,row in enumerate(R):
            if not D[i]:continue
            a=sum((w*V[k-1][j] for j,w in row),zero)
            a-=sum((L[s]*V[k-s][i] for s in range(1,k+1)),zero)
            v[i]=(a%f)/D[i]
        V.append(v)
        rhs={j:(sum((w*v[i] for i,w in R[j]),zero)-
                sum((L[s]*V[k+1-s][j] for s in range(2,k+1)),zero))%f for j in indices}
        a=rhs[j0]
        r=sum((counts[C[j]]*rhs[j] for j in J),zero)
        s=sum((counts[C[j]]*C[j]*rhs[j] for j in J),zero)
        b=(48*r+4*s)/416
        c=(4*r+9*s)/416
        lam=(((t-8)*(a+(t+3)*c)-b)*idet)%f
        L.append(lam)
        v[j0]=lam-c
        z=(a-(t+3)*v[j0]-u*lam)%f
        for j in J:v[j]=(z+(rhs[j]-b-C[j]*c)*ire)%f
    return V,L[:m+1],R,D

def even_series(p,m):
    reps,R,D=walsh_space(p,0)
    assert reps[0]==0
    V=[[P([int(i==0)]) for i in range(len(D))]]
    L=[P([13])]
    for k in range(1,m+1):
        v=[sum((w*V[k-1][j] for j,w in row),zero) for row in R]
        L.append(v[0])
        for i in range(len(v)):
            v[i]-=sum((L[s]*V[k-s][i] for s in range(1,k+1)),zero)
            if i:v[i]=v[i]/D[i]
        assert not v[0]
        V.append(v)
    return V,L,R,D

def strong_check(p,odd,m,X):
    V,L,R,D=(odd_series if odd else even_series)(p,m)
    # Verify residuals of (A + x V_int) v(x) - l(x) v(x).
    err=Q(0)
    for k in range(2*m+1):
        row=[P([]) for _ in R]
        if k<=m:
            row=[-d*a for d,a in zip(D,V[k])]
        if 1<=k<=m+1:
            for i,r in enumerate(R):
                row[i]+=sum((w*V[k-1][j] for j,w in r),zero)
        for s in range(max(1,k-m),min(k,m)+1):
            for i,a in enumerate(V[k-s]):
                row[i]-=L[s]*a
        if k<=m:
            assert all(not (a%f) for a in row)
        else:
            err+=64*max(field_bound(a%f) for a in row)*X**(k-m-1)
    assert V[0][0]==(t+1 if odd else P([1]))
    assert sum(field_bound(v[0])*X**k for k,v in enumerate(V) if k)<= (8 if odd else 0)
    assert sum(field_bound(a)*X**(k-1) for k,a in enumerate(L) if k>=2)+err*X**m<1
    return L,err

def high(m=13):
    X=Q(1,1024)
    B=[strong_check(p,o,m,X) for p in (1,-1) for o in [0,1]]
    # Isolate the largest root of t^3 - 4t^2 - 41t + 68.
    lo,hi=Q(80455000090471,10**13),Q(80455000090472,10**13)
    assert 8<lo<hi<9 and f(fmpq(lo.numerator,lo.denominator))<0<f(fmpq(hi.numerator,hi.denominator))
    def bounds(a):
        u=[Q(int(z.p),int(z.q)) for z in a.coeffs()]
        return (sum(min(v*lo**j,v*hi**j) for j,v in enumerate(u)),
                sum(max(v*lo**j,v*hi**j) for j,v in enumerate(u)))
    for label,weights in [("gap",(1,-1,-1,1)),("first",(0,-1,0,1))]:
        diff=[sum((s*v for s,v in zip(weights,L)),zero) for L in zip(*(L for L,e in B))]
        assert diff[:3]==[0]*3
        assert diff[3]==(12591*t**2+981*t-823716)/395876
        leadlo,leadhi=bounds(diff[3])
        err=sum(max(map(abs,bounds(a)))*X**(k-3) for k,a in enumerate(diff) if k>3)
        err+=sum(abs(w)*e for w,(L,e) in zip(weights,B))*X**(m-2)
        assert -Q(203864,10**8)<leadlo<=leadhi<-Q(203863,10**8)
        assert err<Q(1,1000)
        print("strong",label,"leading (12591*rho^2 + 981*rho - 823716)/395876",
              "error < 1/1000 after division by x^3")
def weak(p,par,m):
    # Ground-layer quotient. y(g) is the largest eigenvalue of g*A-D.
    R,D,W=signed_space(p,par,0,0,1)
    n=len(R)
    assert min(q for q in D if q)>3
    i,k=[i for i in range(n) if not D[i]]
    r=dict(R[i])[k]
    assert r*dict(R[k])[i]==6 and len([j for j,v in R[i] if not D[j]])==1
    assert len([j for j,v in R[k] if not D[j]])==1
    # Each coefficient is a pair (x,y) for x+y*sqrt(6).
    v=[([Q(int(j==i)) for j in range(n)],[Q(int(j==k),r) for j in range(n)])]
    eig=[(Q(0),Q(0)),(Q(0),Q(1))]
    def component(j,d):
        a=sum(b*v[d-1][0][l] for l,b in R[j])
        b=sum(b*v[d-1][1][l] for l,b in R[j])
        for l in range(1,d+1):
            p,q=eig[l]
            u,t=v[d-l]
            a-=p*u[j]+6*q*t[j]
            b-=p*t[j]+q*u[j]
        return a,b
    for d in range(1,m):
        V,U=[Q(0)]*n,[Q(0)]*n
        for j in range(n):
            if D[j]:
                a,b=component(j,d)
                V[j],U[j]=a/D[j],b/D[j]
        v.append((V,U))
        # The residual on the two ground rows excludes y[d+1] and v[d,k].
        eig.append((Q(0),Q(0)))
        a,b=component(i,d+1)
        c,f=component(k,d+1)
        # r*v[d,k]+a+b*sqrt(6)=y[d+1].
        # -sqrt(6)*v[d,k]+c+f*sqrt(6)=sqrt(6)*y[d+1]/r.
        p,q=(a+r*f)/2,(b+r*c/6)/2
        eig[-1]=(p,q)
        V[k],U[k]=(p-a)/r,(q-b)/r
        assert component(i,d+1)==component(k,d+1)==(0,0)
    return eig


def low(m=33):
    X=Q(1,1024)
    B=[weak(p,par,m) for p in (1,-1) for par in (1,-1)]
    y=[(a-c-e+g,b-d-f+h) for (a,b),(c,d),(e,f),(g,h) in zip(*B)]
    assert not any(a or b for a,b in y[:9])
    a,b=y[9]
    cp=charge_paths((-4,)+(0,)*7+(4,))[0]
    cm=charge_paths((-2,)*4+(0,)+(2,)*4)[0]
    assert b==0 and a==Q(9,128*factorial(8))*(cp-cm)/2
    assert a==Q(1111311706387,12888438571008000000)
    print("weak gap leading",a,"equals the shortest-path formula")
    err=sum((abs(u)+3*abs(v))*X**(k-9) for k,(u,v) in enumerate(y) if k>9)
    err+=Q(16)*64**m*X**(m-8)/(1-64*X)
    assert err<a/400
    # Energy of level one is -38 minus the odd branch.
    r=[(c-g,d-h) for (c,d),(g,h) in zip(B[1],B[3])]
    assert r[:4]==[(0,0)]*3+[(0,Q(41,115200))]
    rem=sum((abs(u)+3*abs(v))*X**(k-3) for k,(u,v) in enumerate(r) if k>3)
    rem+=Q(8)*64**m*X**(m-2)/(1-64*X)
    assert rem<Q(41,115200)
    print("weak first leading -41 sqrt(6) / 115200")
if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    high()
    low()
