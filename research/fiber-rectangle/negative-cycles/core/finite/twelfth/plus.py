"""Finite-state certificate on m divisible by 11. Python 3.10+, NumPy."""
from pathlib import Path
import sys
import numpy as np
from minus import p, eleven, Poly, all11, polynomial, diag


def pair(P):
    D = Poly({(i,i+j-1):c for (i,j),c in P.t.items()})
    A = Poly({(i,i+j):j*c for (i,j),c in P.t.items()})
    E = D
    for _ in range(p-2):
        E = E*D
    return D,A,E


def matrices(P):
    D,A,E = pair(P)
    nx = max(i for i,j in A.t)+1
    ny = max(j for i,j in A.t)+1
    for i,j in E.t:
        assert i<=(nx-1)*(p-1) and j<=(ny-1)*(p-1)
    I = [(i,j) for i in range(nx) for j in range(ny)]
    T = np.array([[[E.t.get((p*i+a-k,p*j+a-l),0) for k,l in I]
                   for i,j in I] for a in range(p)],dtype='int32')
    X = np.array([A.t.get(k,0) for k in I],dtype='int32')
    L = np.array([pow(D.t[0,0],-1,p)]+[0]*(len(I)-1),dtype='int32')
    return T,X,L


class Basis:
    def __init__(self):
        self.pivots = []
        self.vs = []

    def insert(self,x):
        x = x.copy()
        for i,r in zip(self.pivots,self.vs):
            x -= (x[i]%p)*r
        x %= p
        piv = np.where(x)[0]
        if not len(piv):
            return
        i = piv[0]
        x = x*pow(int(x[i]),-1,p)%p
        for r in self.vs:
            r[:] = (r-r[i]*x)%p
        self.vs.append(x)
        self.pivots.append(i)

    def closure(self,M,X):
        self.insert(X)
        pos = 0
        while pos<len(self.vs):
            x = self.vs[pos].copy()
            pos += 1
            for y in M@x%p:
                self.insert(y)
        return self


def reduce(T,X,L):
    b = Basis().closure(T.transpose(0,2,1),L)
    A = np.array(b.vs)
    print("observable dimension",len(A))
    t = A@T[:,:,b.pivots]%p
    assert (A@T%p==t@A%p).all() and (L==L[b.pivots]@A%p).all()
    T,L,X = t,L[b.pivots],A@X%p
    b = Basis().closure(T,X)
    B = np.array(b.vs).T
    print("reduced dimension",B.shape[1])
    t = T[:,b.pivots]@B%p
    assert (T@B%p==B@t%p).all() and (X==B@X[b.pivots]%p).all()
    return t,X[b.pivots],L@B%p


def norm(v):
    v = v%p
    i = next((int(x) for x in v if x),1)
    return tuple(map(int,v*pow(i,-1,p)%p))


def states(T,X):
    A = T[0]@X%p
    B = T[0]@A%p
    assert (A==T[0]@B%p).all()
    S = sorted({norm(t@v) for t in T[1:] for v in (A,B)})
    seen = set(S)
    # List iteration visits newly appended entries.
    for x in S:
        for v in T@np.array(x,dtype='int32'):
            y = norm(v)
            if y not in seen:
                S.append(y)
                seen.add(y)
    assert len(S)==2847
    M = {x:i for i,x in enumerate(S)}
    trans = np.array([[M[norm(v)] for v in T@np.array(x,dtype='int32')] for x in S])
    zero = M[(0,)*len(X)]
    assert np.all(trans[zero]==zero)
    # How quickly can a continuation of digits reach zero?
    old = {zero}
    for i in range(1,10):
        old = {j for j,row in enumerate(trans) if any(y in old for y in row)}
        if len(old)==len(S):
            print("every state has a zero continuation of length",i)
            break
    print("h and number of vanishing sections among the 10*11^(h-1) choices")
    for h in (2,3,4,5,6,10,20):
        starts = [M[norm(t@(A if h%2==0 else B))] for t in T[1:]]
        counts = [0]*len(S)
        for j in starts:
            counts[j] += 1
        for _ in range(h-1):
            new = [0]*len(S)
            for n,row in zip(counts,trans):
                if n:
                    for j in row:
                        new[j] += n
            counts = new
        assert sum(counts)==10*11**(h-1)
        print(h,counts[zero],sum(counts))
    return np.array(S[:zero]+S[zero+1:],dtype='int32')


def coefficients(T,L,n):
    a = [L]
    for j in range(1,n+1):
        a.append(a[j//p]@T[j%p]%p)
    return np.array(a,dtype='int32')


def probe(Q,T,L):
    # i=c+11*j for 0<=c<=10, 0<=j<=5.
    n = 6*p
    C = Q@coefficients(T,L,n-1).T%p
    D,A,E = pair(polynomial(all11.TABLES[0]))
    assert len(Q)==2846
    for r in range(1,6):
        A = (A*E).cartier()
        if r==1:
            start = A.t
        H = diag(A,D,n)
        delta = [(H[j*p]-H[j])%p for j in (1,2,3)]
        print("layer class",r,"discrepancies",delta)
        assert bool(delta[0])==(r!=5) and delta[1] and delta[2]
        for j in range(p,n,p):
            H[j] = H[j//p]
        totals = np.zeros(6,dtype='int64')
        for b in range(1,6):
            w = 2*b*b%p
            e = [1]
            for i in range(1,n):
                e.append(w*sum(e[j]*H[i-j] for j in range(i))*pow(i,-1,p)%p if i%p else 0)
            M = np.array([[e[i-j] if i>=j else 0 for j in range(n)]
                          for i in range(n)],dtype='int32')
            vals = (C@M.T%p).reshape(-1,6,p)
            assert not np.any(np.all(vals==0,axis=1))
            totals += np.bincount(np.argmax(vals!=0,axis=1).ravel(),minlength=6)
        print("first nonzero at j=0..5",*totals)
        assert sum(totals)==2846*5*11
        A = (A*E).cartier()
    assert (A*E).cartier().t==start


def main():
    assert p==11
    T,X,L = reduce(*matrices(eleven.load()["P"]))
    Q = states(T,X)
    probe(Q,T,L)


if __name__=="__main__":
    if not __debug__:
        sys.exit("Use assertions")
    main()
