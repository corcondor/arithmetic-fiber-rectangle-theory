"""Full-space isolation of the first doublet. Acceptance tests use integers.
Original idea by Yuta Shibahara. Joint research by Yuta Shibahara and AI.
"""
import os
for var in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS"):
    os.environ[var]="1"
import numpy as np
from orbits import sectors, signed_space, symmetric

def positive(H):
    # H is a Python integer matrix scaled by 2^24.
    n=len(H)
    assert all(type(t) is int and abs(t)<2**42 for row in H for t in row)
    A=np.array(H,dtype=np.int64)
    assert (A.T==A).all()
    # Only a proposal. The certificate is R = 2^20 H - L L^t.
    L=np.linalg.cholesky(A*2.**-24-np.eye(n))
    T=[[round(float(t)*2**22) for t in row] for row in L]
    assert max(sum(x*x for x in row) for row in T)<2**62
    B=np.array(T,dtype=np.int64)
    R=((A<<20)-B@B.T).tolist()
    assert all(row[i]*2>sum(map(abs,row)) for i,row in enumerate(R))

def eigenvector(G,x):
    A,D=symmetric(*G)
    n=len(D)
    A.flat[::n+1]-=x*D
    return np.linalg.eigh(A)[1][:,-1]

def interlace(G,n,m,u):
    # x=n/8, b=m/8. Positive on all or modulo one dimension.
    R,D,W=G
    H=[]
    for i,(w,j) in enumerate(zip(W,D)):
        row=[0]*len(D)
        row[i]=w*(m+j*n)
        for l,c in R[i]:
            row[l]-=8*w*c
        H.append([(a<<24)+u[i]*u[k] for k,a in enumerate(row)])
    positive(H)

def lower(G,x,ends,lift):
    R,D,W=G
    v=[round(float(t)*2**22) for t in eigenvector(G,x)/np.sqrt(W)]
    m=sum(w*y*y for w,y in zip(W,v))
    for n,a in ends:
        # Trial quotient at x=n/8 is > (a+lift)/8.
        assert sum(w*v[i]*(8*sum(c*v[l] for l,c in row)-n*d*v[i])
                   for i,(w,d,row) in enumerate(zip(W,D,R)))>(a+lift)*m

def run():
    targets=[(1,57),(3,29),(10,18)]
    for p in (1,-1):
        odd=signed_space(p,-1,0,0,1)
        lower(odd,.2,targets[:2],3)
        lower(odd,.7,targets[1:],4)
        for c in sectors(p):
            G=signed_space(p,*c)
            R,D,W=G
            assert min(D)>=0 and max(D)<=68
            if c[1:]!=(0,0,1):
                for n,m in targets:
                    interlace(G,n,m,[0]*len(W))
                tests=3
            else:
                def vector(x):
                    return [round(float(t)*65536) for t in np.sqrt(W)*eigenvector(G,x)]
                # First interval starts at x=0. Even constant vector, odd arbitrary.
                v=[w*512 for w in W] if c[0]==1 else vector(.125)
                interlace(G,1,57,v)
                v=vector(.1875)
                for n,m in targets[:2]:
                    interlace(G,n,m,v)
                v=vector(.625)
                for n,m in targets[1:]:
                    interlace(G,n,m,v)
                tests=5
            print("packet",p,"character",*c,"dimension",len(W),"tests",tests,flush=True)
    print("All integer tests passed.")
if __name__=="__main__":
    run()
