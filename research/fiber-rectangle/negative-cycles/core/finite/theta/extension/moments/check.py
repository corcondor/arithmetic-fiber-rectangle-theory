"""Exact modular computation for the residue polynomials. No dependencies."""
from math import factorial, comb
if not __debug__:
    raise RuntimeError('Enable assertions')
def data(M,mod):
    w=[0,1];v=[0,1];W2=[0,1];iv2=(mod+1)//2
    for n in range(2,M+1):
        w.append(sum((1-2*j)*v[j]*w[n-j] for j in range(1,n))%mod)
        W2.append(sum(w[j]*w[n+1-j] for j in range(1,n+1))%mod)
        v.append((n+1)*iv2*W2[n]%mod)
    K=[0]+[sum(W2[j]*w[n+1-j] for j in range(1,n+1))%mod for n in range(1,M+1)]
    beta=[0]+[sum((j*v[j]*W2[n+1-j]-iv2*v[j]*v[n+1-j]) for j in range(1,n+1))%mod for n in range(1,M+1)]
    assert beta[1]==iv2 and K[1]==1
    return K,beta
def N(m,K,nmax,mod):
    f=2*m*m*(m+1)
    G=[1];U=[0];D=[0]
    for n in range(1,nmax+1):
        U.append(sum(G[i]*K[n-i] for i in range(n))%mod)
        D.append((n*U[n]+f*sum(U[i]*U[n-i] for i in range(1,n)))%mod)
        DD=n*D[n]+f*sum(U[i]*D[n-i] for i in range(1,n))
        G.append((-(6*m*m+4*m)*U[n]+(6*m+2)*D[n]-2*DD)%mod)
    return [f*t%mod for t in U]
def valuation(k,p):
    assert k>0
    count=0
    while k%p==0:k//=p;count+=1
    return count
def units(p,M):
    V=[0];inv=[0]
    for i in range(1,M+1):
        d=valuation(i,p)
        V.append(V[-1]+d)
        inv.append(i//p**d)
    return V,inv
def sample(p,r,j,b,q,s,digits,K,beta,V,inv):
    m=r+p*(j*q+b)
    vq=V[q];v=V[m-1]-q-vq
    mod=p**(v+digits)
    # z[t] = original reversed coefficient * p^v_p(t!).
    z=[1]
    for t in range(1,m):
        u=V[t-1]
        val=sum(z[i]*K[t-i]*p**(u-V[i]) for i in range(t))
        f=2*(m-t)**2*(m+1-t)
        z.append(f*val*pow(inv[t],-1,mod)%mod)
    u=V[m-1]
    v0=sum(z[i]*beta[m-i]*p**(u-V[i]) for i in range(m))%mod
    assert v0%p**v==0
    return v0//p**v*(factorial(q)//p**vq)*pow(s,-q,p**digits)%p**digits
def diff(ys):
    T=[]
    while ys:
        T.append(ys[0])
        ys=[x-y for x,y in zip(ys[1:],ys)]
    return T
def runs(p,r,j,extra=1):
    M=max(r+p*(j*(j-1+extra)+j-1),p*(j+1))
    V,inv=units(p,M)
    mod=p**max(2,V[M-1]+1)
    K,beta=data(M,mod)
    n=N(r,K,p*(j+1),p*p)
    d=[(n[i*p]-n[i])*pow(i,-1,p)%p for i in range(1,j+2)]
    s=d[j-1]
    assert all(a==0 for a in d[:j-1]) and s
    n1=N(r+p,K,p,p*p)[p]
    gamma=(j*((n1-n[p])//p)+d[j]*pow(s,-1,p))%p
    print('p,r,j,s,gamma',p,r,j,s,gamma)
    for b in range(j):
        ys=[sample(p,r,j,b,q,s,1,K,beta,V,inv) for q in range(b+1+extra)]
        D=[a%p for a in diff(ys)]
        if b==0: C0=D[0]
        assert not any(D[b+1:]) and (D[b]-C0*gamma**b)%p==0
        roots=[z for z in range(p) if not sum(c*comb(z,i) for i,c in enumerate(D))%p]
        print('  b, Newton, roots',b,D[:b+1],roots if len(roots)<p else 'all')
    return s
if __name__=='__main__':
    for p,r,j in [(11,6,2),(13,5,3),(13,9,2),(19,8,2),(31,6,2),(31,8,2),(31,9,2),(31,24,2),(43,3,2),(509,56,3)]:
        runs(p,r,j,0 if p>100 else 2)
    print('PASS')
