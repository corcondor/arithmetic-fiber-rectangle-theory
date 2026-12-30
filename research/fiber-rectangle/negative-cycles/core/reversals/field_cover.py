"""Global certificates for the two 13-site Hamiltonians.

Floating point proposes integer polynomials only. All acceptance tests,
coverage, derivative and root brackets use exact arithmetic.
Original idea by Yuta Shibahara. Joint research by Yuta Shibahara and AI.
"""

import os
for var in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS"):
    os.environ[var]="1"
from math import isqrt,lcm
from fractions import Fraction as Q
import numpy as np
from anchors import ANCHORS,matrices
from wells import levels,quotient,table
if not __debug__:
    raise RuntimeError("Keep assertions enabled")

S=1<<184
RAD=128
FUDGE=Q(RAD+1,RAD)

def sparse(R,D,low,den,c,b,v,part):
    # den*(M(c+bt))_part v. c and b have been scaled by den.
    if part==1 and not low:
        return [-b*d*x for d,x in zip(D,v)]
    a=[sum(w*v[j] for j,w in row) for row in R]
    if part==1:
        return [b*x for x in a]
    u,w=(c,den) if low else (den,c)
    return [u*y-w*d*x for x,d,y in zip(v,D,a)]

def suggest(R,E,W,low,mid,rad,order):
    A,d,w=matrices(R,E,W)
    D=[v+38 for v in E]
    den=lcm(mid.denominator,rad.denominator)
    c,b=int(mid*den),int(rad*den)
    M=(A*float(mid)-np.diag(d)) if low else (A-np.diag(d)*float(mid))
    n=len(R)
    e,C=np.linalg.eigh(w[:,None]**.5*M/w[None,:]**.5)
    v=C[:,-1]/w**.5
    idx=abs(v).argmax()
    v/=v[idx]
    B=np.zeros((n+1,n+1))
    B[:n,:n]=M-e[-1]*np.eye(n)
    B[:n,-1]=-v
    B[-1,idx]=1
    Rinv=np.linalg.inv(B)[:,:n]
    V=[]; L=[]
    for k in range(order+1):
        if not k:
            x=[int(round(float(y)*S)) for y in v]
            mu=int(round(float(e[-1])*S))
            rhs=[0]*n
        else:
            x=[0]*n
            mu=0
            rhs=[z*S for z in sparse(R,D,low,den,c,b,V[-1],1)]
            for j in range(1,k):
                u=L[j]*den
                rhs=[a-u*z for a,z in zip(rhs,V[k-j])]
        for _ in range(7):
            a=sparse(R,D,low,den,c,b,x,0)
            if not k:
                f=[mu*den*z for z in x]
            else:
                f=[den*(L[0]*z+mu*y) for z,y in zip(x,V[0])]
            vals=[(q-u*S-vv)/(den*S) for q,u,vv in zip(f,a,rhs)]
            delta=[int(round(float(y))) for y in Rinv@np.array(vals)]
            delta[idx]=0
            x=[s+t for s,t in zip(x,delta)]
            mu+=delta[n]
            if max(map(abs,delta))<3:
                break
        V.append(x);L.append(mu)
    return V,L

def norm(w,v):
    return isqrt(sum(a*x*x for a,x in zip(w,v)))

def certificate(R,E,W,low,mid,rad,V,L):
    # Check the polynomial pair in the original, weighted class basis.
    assert all(type(a) is int for a in L)
    assert len(L)==len(V) and all(len(t)==len(R) and all(type(a) is int for a in t) for t in V)
    D=[x+38 for x in E]
    w=[W[i] for i in range(len(R))]
    den=lcm(mid.denominator,rad.denominator)
    c,b=int(den*mid),int(den*rad)
    a=mid-rad
    m=a if low else Q(1)
    if rad*(13 if low else 68)*16>RAD*m:
        return None
    # The second eigenvalue is at most b0 times g (low), or b0 (high).
    b0=Q(24,16) if low else min(Q(u,16) for i,u in ANCHORS if Q(i,128)<=a)
    scalar=L[0]-sum(map(abs,L[1:]))
    if Q(scalar,S) <= b0*(mid+rad if low else 1)+m/4:
        return None
    l=norm(w,V[0])
    if not l or 8*sum((1+norm(w,x))*FUDGE**j for j,x in enumerate(V) if j)>l:
        return None
    # Exact coefficients of den*S^2 (M(t) v(t) - p(t) v(t)).
    n=len(R)
    err=Q(0)
    for k in range(2*len(V)-1):
        res=[0]*n
        for j in (0,1):
            if 0<=k-j<len(V):
                t=sparse(R,D,low,den,c,b,V[k-j],j)
                res=[u+v*S for u,v in zip(res,t)]
        for j in range(max(0,k+1-len(V)),min(len(V),k+1)):
            r=den*L[j]
            res=[u-r*v for u,v in zip(res,V[k-j])]
        err+=(norm(w,res)+1)*FUDGE**k
    err/=den*S*l
    if err>m/128:
        return None
    return 8*err


def horner(p,z):
    v=Q(0)
    for a in p[::-1]:
        v=v*z+a
    return v

def point(p,e,z):
    a=horner(p,z)
    return 1 if a>e else -1 if a < -e else 0

def sign(p,e):
    r=sum(abs(a) for a in p[1:])+e
    return 1 if p[0]>r else -1 if p[0]<-r else 0

def derive(p,rad):
    return [p[i]*i/rad for i in range(1,len(p))]

def bracket(p,e,mid,rad,sgn):
    # Proposal by exact bisection, accepted only at separated endpoints.
    a,b=Q(-1),Q(1)
    for k in range(100):
        s=(a+b)/2
        if horner(p,s)*sgn>0:
            b=s
        else:
            a=s
    v=mid+rad*(a+b)/2
    den=10**16
    t=den//v
    # Work in g even when the polynomial parameter is the reciprocal field.
    for l in (1,2,5):
        L,U=Q(t+1-l,den),Q(t+l,den)
        x,y=(1/U-mid)/rad,(1/L-mid)/rad
        if (-1<=x<y<=1 and point(p,e,x)==-sgn and point(p,e,y)==sgn):
            return (t+1-l,t+l)
    return None

def decide(low,mid,rad,p,err):
    r=rad/RAD
    d=derive(p,rad)
    u=derive(d,rad)
    ed,eu=err/r,2*err/r**2
    if low:
        # Energy and magnetization contrasts have opposite signs to Delta y and
        # the same sign as (Delta y)' respectively.
        if sign(p,err) and sign(d,ed):
            return (-sign(p,err),sign(d,ed),None)
        return None
    # High field. The magnetization contrast is p - x p', derivative -x p''.
    m=p[:]
    for j,a in enumerate(d):
        m[j]-=a*mid
        m[j+1]-=a*rad
    em=err+(mid+rad)*ed
    out=[]
    root=None
    for name,v,e,ds in (("E",p,err,sign(d,ed)),("M",m,em,-sign(u,eu))):
        s=sign(v,e)
        if not s and ds:
            l=point(v,e,Q(-1))
            h=point(v,e,Q(1))
            if l and l==h:
                s=l
            elif l==-ds and h==ds and root is None:
                box=bracket(v,e,mid,rad,ds)
                if box is None:
                    return None
                root=(name,*box)
                out.append(0)
                continue
        if not s:
            return None
        out.append(-s if name=="E" else s)
    return (*out,root)

def test(graphs,low,lo,hi,order):
    mid,rad=(lo+hi)/2,(hi-lo)/2
    if rad*(13 if low else 68)*16>RAD*(lo if low else 1):
        return None
    total=Q(0)
    ps=[]
    for G in graphs:
        V,L=suggest(*G,low,mid,rad,order)
        eps=certificate(*G,low,mid,rad,V,L)
        if eps is None:
            return None
        total+=eps
        ps.append(L)
    p=[Q(u-v,S) for u,v in zip(*ps)]
    return decide(low,mid,rad,p,total)

def cover(graphs,low,a,b,order,depth=0):
    row=test(graphs,low,a,b,order)
    if row is None:
        assert depth<16,(low,a,b)
        m=(a+b)/2
        yield from cover(graphs,low,a,m,order,depth+1)
        yield from cover(graphs,low,m,b,order,depth+1)
    else:
        yield a,b,*row

def run():
    graphs=[quotient(levels(table(s))) for s in [1,-1]]
    roots=[]
    for low in (True,False):
        ends=([Q(1,2**k) for k in range(10,-1,-1)] if low else
              [Q(1,1024)]+[Q(i,128) for i in (2,4,6,8,11,15,19,22,25,28,32,40,48,56,64,80,96,112,128)])
        current=Q(1,1024)
        count=0
        for a,b in zip(ends,ends[1:]):
            for u,v,e,m,root in cover(graphs,low,a,b,28):
                assert u==current and u<v
                current=v
                count+=1
                print("g" if low else "x",u,v,e,m,root if root is not None else "-",flush=True)
                if root is not None:
                    roots.append(root)
        assert current==1
        print("total",count)
    assert sorted(r[0] for r in roots)==["E","M","M"]
    print("g roots, endpoints scaled by 10^16")
    for root in sorted(roots,key=lambda r:r[1]):
        print(*root)

if __name__=="__main__":
    run()
