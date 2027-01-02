"""Two-copy Dirichlet threshold and many-copy expansion for the cubic oscillator.
The solver proposes a vector. The certificate uses only Python integers.
Original idea by Yuta Shibahara. Joint research by Yuta Shibahara and AI.
"""
import os
for key in ["MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"]:
    os.environ[key]="1"
import sys
from math import factorial, isqrt
from fractions import Fraction as F
from collections import Counter
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve
from finite_levels import rates,W

if not __debug__:raise RuntimeError("Keep assertions enabled")

def row(i,j):
    b,d=rates(i)
    c,e=rates(j)
    yield (i,j),b+c+d+e
    yield (i+1,j),-b
    yield (i,j+1),-c
    yield (i-1,j),-d
    yield (i,j-1),-e


def enclosure(N=82,digits=32):
    scale=10**65
    keys=[(i,j) for i in range(N+1) for j in range(N+1) if i+j]
    ids={k:i for i,k in enumerate(keys)}
    entries=[(ids[t],ids[v],a) for t in keys for v,a in row(*t) if v in ids and a]
    ii,jj,aa=map(np.array,zip(*entries))
    A=sp.coo_matrix((aa,(ii,jj)),shape=(len(keys),len(keys))).tocsc()
    last=sp.csr_matrix(([1.0],([0],[0])),shape=(1,len(keys)))
    x=scale//3
    f={k:scale for k in keys}
    def residual(t):
        return scale*sum(a*f.get(v,0) for v,a in row(*t))-x*f.get(t,0)
    for _ in range(10):
        g=np.array([f[k]/scale for k in keys])
        r=np.array([residual(k)/(scale*scale) for k in keys])
        C=sp.bmat([[A-sp.eye(len(keys))*(x/scale),sp.csc_matrix(-g[:,None])],
                   [last,None]],format='csc')
        corr=spsolve(C,np.r_[-r,0.0])
        for k,z in zip(keys,corr[:-1]):f[k]+=round(float(z)*scale)
        x+=round(float(corr[-1])*scale)
        if max(abs(v) for v in corr)<1e-46:break
    # Exact residual on the full quadrant with (0,0) removed.
    # The first omitted row and column are the only nonzero residuals
    # outside the square, and are included here.
    weights=[2**i*factorial(N+1)//factorial(i) for i in range(N+2)]
    norm2=sum(weights[i]*weights[j]*f[i,j]**2 for i,j in keys)
    err2=sum(weights[i]*weights[j]*residual((i,j))**2
             for i in range(N+2) for j in range(N+2) if i+j)
    width=10**(65-digits)
    base=x//width
    eps=min(x-base*width,(base+1)*width-x)
    assert norm2>0 and err2<eps**2*norm2
    assert 0<base and base+1<2*10**digits
    print("two copies, N =",N,"sites in trial square",len(keys))
    print("lower 0."+str(base).zfill(digits),"width 10^-"+str(digits),"integer residual OK")
    return F(base,10**digits)


def series(order=8):
    # Central moments of the spectral measure at zero. The Jacobi matrix
    # is diagonal-conjugate to a tridiagonal matrix with integral entries.
    y={0:1}
    m=[1]
    for k in range(2*order):
        def it(i):
            b,d=rates(i)
            return (b+d-12)*y.get(i,0)-b*y.get(i+1,0)-d*y.get(i-1,0)
        y={i:it(i) for i in range(k+2)}
        m.append(y[0])
    assert m[:5]==[1,0,72,0,7776]
    print("one-coordinate central moments",*m[:7])
    # Formal log of the exponential generating function, then exp(d log M).
    h=[F(a,factorial(i)) for i,a in enumerate(m)]
    log=[F(0)]
    for i in range(1,len(h)):
        log.append(h[i]-sum((j*log[j]*h[i-j] for j in range(1,i)),F(0))/i)
    H=[F(0)]*(order+1)
    b=[F(1)]
    for t in range(order+1):
        for k,c in enumerate(b):
            if 0<=k-t<=order:
                H[k-t]+=F((-1)**k*factorial(k),12**k)*c
        b=[sum((b[j]*log[k-j] for j in range(min(k,len(b)))),F(0))/(t+1) for k in range(len(h))]
    L=[F(1)]
    for i in range(1,order+1):
        L.append(-sum(H[j]*L[i-j] for j in range(1,i+1)))
    assert L[:4]==[1,F(-1,2),F(-1,2),F(-7,8)]
    print("12d times the reduced inverse moment",*H)
    print("threshold divided by 12d exp(-2d)",*L)


def twins(tau):
    sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"eighth"))
    import bounds
    cwd=Path.cwd()
    try:
        os.chdir(Path(bounds.__file__).resolve().parent)
        E={p:len(a|b) for p,(a,b) in bounds.read().items()}
    finally:
        os.chdir(cwd)
    for M in [5000,10000]:
        pairs=[p for p in E if p+2 in E and p+2<=M]
        ties=[p for p in pairs if E[p]==E[p+2]==0]
        hist=Counter((E[p],E[p+2]) for p in pairs)
        k=max(E.values())
        scale=10**50
        energy=0
        for i in range(k+1):
            for j in range(k+1):
                for a,b in [(hist[i,j],(i+1)*hist[i+1,j]),(hist[j,i],(i+1)*hist[j,i+1])]:
                    energy+=W(i)*(2*a+b-2*F(isqrt(2*a*b*scale**2),scale))
        energy/=len(pairs)
        floor=energy-F(4*(k+1)*sum(W(i) for i in range(k+1)),scale*len(pairs))
        assert floor>2 and tau<1 and int(floor*10**6)==int(energy*10**6)
        print("p+2 <=",M,"pairs",len(pairs),"both good",*sorted(ties),"joint energy floor x10^6",int(energy*10**6))
    assert sorted(ties)==[311,1289,5279]


if __name__=="__main__":
    cut=enclosure()
    series()
    twins(cut)
