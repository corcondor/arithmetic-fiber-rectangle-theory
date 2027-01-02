"""Certify all gap and first-excitation comparisons at intermediate fields.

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
from orbits import signed_space
from field_cover import sparse,norm,horner,point,sign,derive,bracket
if not __debug__:
    raise RuntimeError("Keep assertions enabled")

S=1<<184
RAD=128
FUDGE=Q(RAD+1,RAD)


def matrices(R,D,W):
    n=len(D)
    A=np.zeros((n,n),dtype=np.int64)
    for i,L in enumerate(R):
        for j,c in L:A[i,j]=c
    return A,np.asarray(D),np.asarray(W)

def bound(low,z):
    x=1/z if low else z
    if x<=Q(1,8):b=11-31*x
    elif x<=Q(3,8):b=Q(57,8)-14*(x-Q(1,8))
    elif x<=Q(10,8):b=Q(29,8)-Q(11,7)*(x-Q(3,8))
    else:b=Q(9,4)
    return z*b if low else b

def suggest(R,D,W,low,mid,rad,order):
    A,d,w=matrices(R,D,W)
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

def certificate(R,D,W,low,mid,rad,V,L):
    # Check the polynomial pair in the original, weighted class basis.
    assert all(type(a) is int for a in L)
    assert len(L)==len(V) and all(len(t)==len(R) and all(type(a) is int for a in t) for t in V)
    w=[W[i] for i in range(len(R))]
    den=lcm(mid.denominator,rad.denominator)
    c,b=int(den*mid),int(den*rad)
    a=mid-rad
    m=a/2 if low else min(a*2,Q(1))
    # At every real point the Rayleigh residual separates the largest
    # eigenvalue. For a root cell we also check the Cauchy disk size.
    b0,b1=bound(low,a),bound(low,mid+rad)
    scalar=Q(L[0],S)-(b0+b1)/2-abs(Q(L[1],S)-(b1-b0)/2)-Q(sum(map(abs,L[2:])),S)
    if scalar <= m/4:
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


def test(graphs,low,lo,hi,order):
    mid,rad=(lo+hi)/2,(hi-lo)/2
    parts=[]
    for G in graphs:
        V,L=suggest(*G,low,mid,rad,order)
        eps=certificate(*G,low,mid,rad,V,L)
        if eps is None:
            return None
        parts.append((eps,L))
    out=[]
    for label,weights in [("gap",(1,-1,-1,1)),("first",(0,-1,0,1))]:
        total=sum(abs(w)*e for w,(e,L) in zip(weights,parts))
        p=[Q(sum(w*L[j] for w,(e,L) in zip(weights,parts)),S) for j in range(order+1)]
        s=sign(p,total)
        if s:
            out.append((s,None))
            continue
        # Cauchy derivatives only used below.
        m=lo/2 if low else min(lo*2,Q(1))
        if low or rad*68*16>m*RAD:
            return None
        ds=sign(derive(p,rad),total*RAD/rad)
        if not ds:return None
        l=point(p,total,Q(-1))
        h=point(p,total,Q(1))
        if l and l==h:
            out.append((l,None))
        elif l==-ds and h==ds:
            box=bracket(p,total,mid,rad,ds)
            if box is None:return None
            out.append((0,(label,*box)))
        else:
            return None
    return out

def cover(graphs,low,a,b,order,depth=0):
    row=test(graphs,low,a,b,order)
    if row is None:
        assert depth<16,(low,a,b)
        m=(a+b)/2
        yield from cover(graphs,low,a,m,order,depth+1)
        yield from cover(graphs,low,m,b,order,depth+1)
    else:
        yield a,b,row

def run():
    graphs=[signed_space(p,par,0,0,1) for p in (1,-1) for par in (1,-1)]
    roots=[]
    for low in (True,False):
        ends=([Q(1,2**k) for k in range(10,0,-1)]+[Q(4,5),Q(1)] if low else
              [Q(1,2**k) for k in range(10,3,-1)]+[Q(i,128) for i in (12,16,20,24,28,32,40,48,56,64,80,96,112,128)])
        current=Q(1,1024)
        count=0
        for a,b in zip(ends,ends[1:]):
            for u,v,row in cover(graphs,low,a,b,36 if low else 24):
                assert u==current and u<v
                current=v
                count+=1
                assert row[1]==(-1,None)
                if low:assert row[0]==(1,None)
                z=[s if s else root for s,root in row]
                print("g" if low else "x",u,v,*z,flush=True)
                roots.extend(root for s,root in row if not s)
        assert current==1
        print("total",count)
    assert roots==[("gap",27932905194886613,27932905194886614)]
    print("g roots, endpoints scaled by 10^16")
    for root in sorted(roots,key=lambda r:r[1]):
        print(*root)

if __name__=="__main__":
    run()
