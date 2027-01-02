"""Three independent calculations of the first discrepancy. Python 3.10+."""
from itertools import permutations
from math import isqrt


def first(seq):
    return next(((i+1,v) for i,v in enumerate(seq) if v),None)


def direct(p,r,N):
    # Integer triangular W, then U, with every reduction made modulo p.
    W=[0,1]
    V=[0]
    for j in range(1,N+1):
        if j>1:
            W.append(sum(W[j-i]*(1-2*i)*V[i] for i in range(1,j))%p)
        V.append(sum(i*W[i]*W[j+1-i] for i in range(1,j+1))%p)
    sq=[sum(W[i]*W[j-i] for i in range(1,j))%p for j in range(N+2)]
    K=[0]+[sum(W[i]*sq[j+2-i] for i in range(1,j+1))%p for j in range(1,N+1)]
    u,v,w,g=[0],[0],[0],[1]
    f=2*r*r*(r+1)%p
    for j in range(1,N+1):
        u.append(sum(K[i]*g[j-i] for i in range(1,j+1))%p)
        v.append((j*u[j]+f*sum(u[i]*u[j-i] for i in range(1,j)))%p)
        w.append((j*v[j]+f*sum(u[i]*v[j-i] for i in range(1,j)))%p)
        g.append(-2*((3*r*r+2*r)*u[j]-(3*r+1)*v[j]+w[j])%p)
    return [(u[p*i]-u[i])%p for i in range(1,N//p+1)]


def branch(p,N):
    a=[1]
    for i in range(1,N+1):
        a.append((-i*(2*i-1)*a[-1]-sum(a[i-j]*a[j] for j in range(1,i)))%p)
    return a


def resonances(p,r,N):
    a=branch(p,N)
    y=[1]
    J=[0]
    h=[]
    for n in range(1,N+1):
        J.append((2*(n+r)*sum(a[n-i-1]*(i+r)*y[i] for i in range(n))
                  -sum(a[n-i]*J[i] for i in range(n)))%p)
        v=((n+r)*J[n]+sum(a[n-i]*i*y[i] for i in range(n)))%p
        if n%p:
            y.append(-v*pow(n,-1,p)%p)
        else:
            y.append(0)
            h.append(v)
    return h


def curvature(p,r,N):
    # Lists of coefficients through s^N. Packed products have no carries.
    width=((N+1)*(p-1)**2).bit_length()
    mask=(1<<width)-1

    def prod(x,y):
        X=sum(z<<(i*width) for i,z in enumerate(x))
        Y=sum(z<<(i*width) for i,z in enumerate(y))
        Z=X*Y
        return [((Z>>(i*width))&mask)%p for i in range(N+1)]

    a=branch(p,N//2)
    ia=[1]
    for i in range(1,len(a)):
        ia.append(-sum(a[i-j]*ia[j] for j in range(i))%p)
    a=[a[i//2] if i%2==0 else 0 for i in range(N+1)]
    ia=[ia[i//2] if i%2==0 else 0 for i in range(N+1)]
    unit=[1]+[0]*N
    zero=[0]*(N+1)
    assert prod(a,ia)==unit
    T=[]
    for c in range(3):
        x,y,z=[unit if j==c else zero for j in range(3)]
        for _ in range(p):
            iy,az,ax=prod(ia,y),prod(a,z),prod(a,x)
            x,y,z=([(-iy[i]-(i-1)*x[i-1]*(i>0))%p for i in range(N+1)],
                   [(-az[i]-i*y[i-1])%p for i in range(N+1)],
                   [(2*y[i]+(4*r*ax[i-1]-(i-1)*z[i-1])*(i>0))%p
                    for i in range(N+1)])
        T.append((x,y,z))
    assert all(sum(T[j][j][i] for j in range(3))%p==0 for i in range(N+1))
    assert sum(T[j][k][0]*T[k][j][0] for j in range(3) for k in range(3))%p==(-4)%p
    det=[0]*(N+1)
    for i,j,k in permutations(range(3)):
        z=prod(prod(T[0][i],T[1][j]),T[2][k])
        sign=1 if j==(i+1)%3 else -1
        det=[(v+sign*w)%p for v,w in zip(det,z)]
    assert not det[0] and not any(v for i,v in enumerate(det) if i%p)
    return first(det[1:])


def bound(p):
    return (5*(p+2)*(p+3)-6)//12


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print("p r depth cutoff delta(first)  detPsi(first) or None")
    counts=[0]*5
    matrices=0
    for p in range(5,44):
        if any(p%q==0 for q in range(2,isqrt(p)+1)):
            continue
        for r in range(1,p-1):
            kmax=bound(p) if (p,r) in [(5,3),(7,1)] else 4
            delta=first(direct(p,r,p*kmax))
            f=2*r*r*(r+1)%p
            res=first(resonances(p,r,p*kmax))
            assert res==(None if delta is None else (delta[0],f*delta[1]%p))
            if delta is None:
                assert kmax==bound(p)
            counts[delta[0] if delta else 0]+=1
            if p<=19 or not delta or delta[0]>1:
                N=((2*delta[0]+1)*p if delta else (2*kmax+1)*p)
                curv=curvature(p,r,N)
                assert curv==(None if delta is None else
                              ((2*delta[0]+1)*p,4*f*delta[1]%p))
                matrices+=1
                if not delta or delta[0]>1:
                    print(p,r,kmax,delta,curv)
    print("All 5 <= p <= 43 and 1 <= r <= p-2, counts for infinity,1,2,3,4",counts)
    print("Independent rank-three matrices",matrices)
    p,r=509,56
    res=first(resonances(p,r,p*3))
    assert res==(3,252) and res[1]*pow(2*r*r*(r+1),-1,p)%p==379
    print("p=509 r=56 direct resonances first",res,"delta_3",379)


if __name__=="__main__":
    main()
