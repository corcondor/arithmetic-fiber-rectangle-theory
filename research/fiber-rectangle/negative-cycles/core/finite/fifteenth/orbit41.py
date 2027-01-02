"""Frobenius orbits of the normalized ODE jets on the CM trace kernels."""
from pathlib import Path
import sys
from collections import Counter
here=Path(__file__).resolve().parent
src=here.parent/'thirteenth'
if not src.is_dir():
    src=here.parent/'finite'/'thirteenth'
sys.path.insert(0,str(src))
from curvature import direct
from trace import lie

p=41
d=242
one=[1]+[0]*(d-1)
beta=[0,1]+[0]*(d-2)

def trim(a):
    while a and not a[-1]:a.pop()
    return a

def divide(x,y):
    x=trim(x[:]);y=trim(y[:])
    z=[0]*max(0,len(x)-len(y)+1)
    inv=pow(y[-1],-1,p)
    while len(x)>=len(y):
        k=len(x)-len(y)
        t=z[k]=x[-1]*inv%p
        for j,c in enumerate(y):x[j+k]=(x[j+k]-t*c)%p
        trim(x)
    return z,x

def gcd(a,b):
    aa=trim(a[:]);bb=trim(b[:])
    while bb:aa,bb=bb,divide(aa,bb)[1]
    return [(x*pow(aa[-1],-1,p))%p for x in aa]

def inner(a,b):
    assert len(a)==len(b)
    return sum(x*y for x,y in zip(a,b))%p

def orbit(H):
    t=one
    cols=[]
    for i in range((d-1)*p+1):
        if i%p==0:
            cols.append(t)
        j=t[-1]
        t=[(x-j*y)%p for x,y in zip([0]+t[:-1],H)]
    rows=list(zip(*cols))
    z=beta
    mat=[]
    for i in range(d):
        mat.append(z)
        z=[inner(u,z) for u in rows]
    assert z==beta
    for q in (2,11):
        assert gcd(H,[(x-y)%p for x,y in zip(mat[d//q],beta)])==[1]
    return mat

def ujet(r,N):
    W=[0,1];V=[0]
    for i in range(1,N+1):
        if i>1:W.append(sum((1-2*j)*W[i-j]*V[j] for j in range(1,i))%p)
        V.append(sum(j*W[j]*W[i-j+1] for j in range(1,i+1))%p)
    A=[sum(W[j]*W[i-j] for j in range(1,i))%p for i in range(N+2)]
    K=[0]+[sum(A[j]*W[i+2-j] for j in range(2,i+2))%p for i in range(1,N+1)]
    f=2*r*r*(r+1)%p
    U=[0];X=[0];Y=[0];G=[1]
    for i in range(1,N+1):
        U.append(sum(K[j]*G[i-j] for j in range(1,i+1))%p)
        X.append((i*U[i]+f*sum(U[j]*U[i-j] for j in range(1,i)))%p)
        Y.append((i*X[i]+f*sum(U[j]*X[i-j] for j in range(1,i)))%p)
        G.append((-2*(3*r*r+2*r)*U[i]+2*(3*r+1)*X[i]-2*Y[i])%p)
    return U

def main():
    H=list(map(int,(here/'hilbert41.txt').read_text().splitlines()[-1].split()))
    assert len(H)==d+1 and H[d]==1 and all(0<=c<p for c in H)
    A=orbit(H)
    print('CM degree, trace of shifted root, norm',d,-H[-2]%p,H[0])
    tr=[d%p]
    for n in range(1,d+1):
        tr.append((-n*H[d-n]-sum(H[d-n+i]*tr[i] for i in range(1,n)))%p)
    Z=[p-1]+[0]*(d-1)+[1]
    g=gcd(Z,[inner(row,tr[1:]) for row in A])
    assert g==[1] and tr[1]==2 and H[0]==10
    alt=[sum((-1)**i*x for i,x in enumerate(col))%p for col in zip(*A)]
    sq=inner(alt,tr[1:])
    C=int((here/'genus41.txt').read_text().splitlines()[1])
    assert sq==3 and sq==193*C*C%p and C*C%p==H[0]
    print('gcd for beta, alternating square, square of real genus coefficient',g,sq,C*C%p)
    lead=[0]+[a%p for _,a,_ in lie(p-2)]
    assert len(lead)==p-1 and all(lead[1:])
    print('initial zeros',[r for r in range(1,p-1) if not lead[r]])
    cnt=Counter();hz=[];nz=[]
    D1=[]; Dalt=[]
    for r in range(p):
        U=ujet(r,d)
        u=U[:d]
        y=[inner(row,u) for row in A]
        g=gcd(Z,y)
        assert g==([40,0,1] if r==30 else [40,1])
        a=inner(alt,u)
        assert a==sum((-1)**j*x for j,x in enumerate(y))%p
        Dalt.append(a)
        cnt[tuple(g)]+=1
        assert y[0]==1 and y[1]==u[p]
        D1.append((y[1]-y[0])%p)
        ds=[(u[p*i]-u[i])%p for i in range(1,6)]
        # Verify all five moments also by folding the Frobenius orbit.
        # Calculate the remainder of X^(41i) by ordinary polynomial division.
        for i in range(1,6):
            a41=divide([0]*(41*i)+[1],H)[1]
            assert ds[i-1]==(inner(u,a41+[0]*(d-len(a41)))-u[i])%p
        assert ds==direct(p,r,d-1)
        if g!=[p-1,1] or not ds[0] or r in (0,p-1):
            print('r, gcd, alternating coefficient, first five discrepancies',r,g,a,ds)
        if not ds[0]:hz.append(r)
        if (U[d]+inner(u,H[:-1]))%p==0:nz.append(r)
    assert hz==[22,38] and nz==[35]
    print(cnt)
    print('first discrepancy roots',hz)
    print('matching at degree 242',nz)
    def interpolate(y):
        c=[(y[0] if k==0 else -sum(y[n]*pow(n,p-1-k,p) for n in range(p)))%p for k in range(p)]
        assert all(sum(x*pow(n,k,p) for k,x in enumerate(c))%p==y[n] for n in range(p))
        return c
    coeff=interpolate(D1)
    print('delta polynomial by interpolation',coeff)
    van=[0,p-1]+[0]*(p-2)+[1]
    P=gcd([0]+[(x+y)%p for x,y in zip([0]+coeff,coeff+[0])],van)
    assert P==[0,16,38,23,1]
    from math import comb
    residue=[(-1)**k*comb(20,k)%p for k in range(21)]
    residue[0]=0
    assert not divide(residue,P)[1]
    Q=gcd(interpolate(Dalt),van)
    assert Q==[11,1]
    print('gcd after multiplying by r(r+1), gcd for the alternating coefficient',P,Q)
    print('quadratic condition checked')

if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    main()
