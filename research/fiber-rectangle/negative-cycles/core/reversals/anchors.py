"""A uniform gap for the leading eigenvalue in the two equitable quotients.
Original idea by Yuta Shibahara. Joint research by Yuta Shibahara and AI.
"""
if not __debug__:
    raise RuntimeError("Keep assertions enabled")

from wells import levels,quotient,table
import os
for variable in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[variable]="1"
import numpy as np
from flint import fmpz_mat

# u/128 is the reciprocal field. b/16 is the upper bound for eigenvalue 2.
ANCHORS=((0,146),(11,116),(19,98),(25,82),(32,61),(64,24))

def matrices(R,E,W):
    n=len(E)
    A=np.zeros((n,n),dtype=np.int64)
    for i,r in enumerate(R):
        for j,c in r:
            A[i,j]=c
    d=np.array([e+38 for e in E],dtype=np.int64)
    w=np.array([W[i] for i in range(n)],dtype=np.int64)
    assert (w>0).all() and d.min()==0 and d.max()<=68
    assert (A.sum(axis=1)==13).all() and (A>=0).all()
    assert ((w[:,None]*A).T==w[:,None]*A).all()
    return A,d,w

def gram(R,E,W,u,b,top):
    # Eigenvectors in floating point are untrusted suggestions.
    # On the low subspace we check G = Y^T W(b/16 I-A+u/128 D) Y > 0.
    A,d,w=matrices(R,E,W)
    H=(w[:,None]**.5*A)/w[None,:]**.5-np.diag(d*(u/128))
    e,C=np.linalg.eigh(H)
    n=len(E)
    B=np.diag(d*u+8*b)-128*A
    if top: # One Rayleigh quotient strictly above threshold.
        v=[int(round(x*2**22)) for x in C[:,-1]/w**.5]
        val=sum(W[i]*v[i]*sum(int(z)*a for z,a in zip(row,v)) for i,row in enumerate(B))
        assert val<0
        return
    X=(C[:,:-1]/w[:,None]**.5)/(b/16-e[:-1])**.5
    scale=2**22
    Y=fmpz_mat([[int(round(a*scale)) for a in r] for r in X])
    U=fmpz_mat([[W[i]*int(b) for b in r] for i,r in enumerate(B)])
    V=Y.transpose()*(U*Y)
    # Integer Frobenius bound implies positivity of every eigenvalue of V.
    T=128*scale**2
    assert V==V.transpose()
    assert 16*sum((int(V[i,j])-(T if i==j else 0))**2
                  for i in range(n-1) for j in range(n-1)) < T*T

def gap():
    for sign in [1,-1]:
        R,E,W=quotient(levels(table(sign)))
        for i,(u,b) in enumerate(ANCHORS):
            gram(R,E,W,u,b,False)
            if i+1<len(ANCHORS):
                gram(R,E,W,ANCHORS[i+1][0],b+8,True)
            else:
                assert 6*16**2>(b+8)**2  # ground two-layer vector at infinity
            print(sign,len(R),u,b,"OK")
    print("gap > 1/2 in the quotient of A - x D for all x >= 0")
if __name__=="__main__":
    gap()
