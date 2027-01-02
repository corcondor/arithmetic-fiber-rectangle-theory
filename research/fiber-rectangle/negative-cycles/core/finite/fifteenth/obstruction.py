"""A bound on CM kernel interpolation, independent of characteristic."""
from math import gcd
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'thirteenth'))
from curvature import direct

def product(a,b,n):
    c=[0]*(n+1)
    for i,x in enumerate(a[:n+1]):
        if x:
            for j in range(min(n+1-i,len(b))):
                c[i+j]+=x*b[j]
    return c

def ode(r,N):
    W=[0,1];V=[0]
    for i in range(1,N+1):
        if i>1:W.append(sum((1-2*j)*W[i-j]*V[j] for j in range(1,i)))
        V.append(sum(j*W[j]*W[i-j+1] for j in range(1,i+1)))
    A=[sum(W[j]*W[i-j] for j in range(1,i)) for i in range(N+2)]
    K=[0]+[sum(A[j]*W[i+2-j] for j in range(2,i+2)) for i in range(1,N+1)]
    f=2*r*r*(r+1)
    U=[0];X=[0];Y=[0];G=[1]
    for i in range(1,N+1):
        U.append(sum(K[j]*G[i-j] for j in range(1,i+1)))
        X.append((i*U[i]+f*sum(U[j]*U[i-j] for j in range(1,i))))
        Y.append((i*X[i]+f*sum(U[j]*X[i-j] for j in range(1,i))))
        G.append((-2*(3*r*r+2*r)*U[i]+2*(3*r+1)*X[i]-2*Y[i]))
    return U,W,V

def prepare(W,V,n):
    sq=product(W,W,n+2)
    a=[1]+[-z for z in V[1:]]
    a2=product(a,a,n+1)
    a3=product(a2,a,n+1)
    b2=product(a2,sq[1:],n+1)
    A=[(i==0)+3*b2[i]-6*a2[i]+4*a3[i] for i in range(n+2)]
    A2=product(A,A,n+1)
    assert A2[:2]==[1,-6]
    # X=1/(j-1728), y=x/288. R=y/X=6x A^2/(1-A^2), x=288y.
    R=[1]
    for i in range(1,n+1):
        num=288**i*6*A2[i]+sum(A2[j+1]*288**j*R[i-j] for j in range(1,i+1))
        assert num%6==0
        R.append(num//6)
    assert R[1]==-720
    return R

def transformed(U,R,n):
    vals=[0]
    F=[u*288**j for j,u in enumerate(U)]
    powers={0:[1],1:R}
    def power(k):
        if k not in powers:
            powers[k]=product(power(k//2),power(k-k//2),n)
        return powers[k]
    def visit(lo,hi,H):
        if hi==lo+1:
            if lo:vals.append(H[lo])
            return
        mid=(lo+hi)//2
        visit(lo,mid,H)
        visit(mid,hi,product(H,power(mid-lo),hi-1))
    visit(0,n+1,F)
    assert vals[1]==288 and vals[2]==288**2*U[2]-1440*288
    return vals

def check(H):
    assert len(H)==243 and H[-1]==1
    n=246
    for r in (1,2,3):
        U,W,V=ode(r,n+1)
        R=prepare(W,V,n)
        for p in (5,7,11,41,113):
            assert [(U[p*i]-U[i])%p for i in (1,2)]==direct(p,r,2*p)
        for tag,values in [('original',U),('trajectory',transformed(U,R,n))]:
            losses=[sum(x*y for x,y in zip(H,values[k:])) for k in range(5)]
            print(r,tag,'first failure mod 41',next((242+i for i,v in enumerate(losses) if v%41),None),
                  'gcd of first 2 through first 5',*[gcd(*losses[:i]) for i in range(2,6)], flush=True)

if __name__=='__main__':
    from hilbert41 import polynomial
    if not __debug__:raise RuntimeError('Use assertions')
    check(polynomial())
