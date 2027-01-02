"""Formal cusp transport from W and a direct check of the operator powers."""
from math import comb, gcd, prod
from fractions import Fraction
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'eleventh'))
from layers import kernel,U_series

ps=[5,7,11,13,17,19,23,29,31,37,41,43]
M=prod(ps)*41**3
N=92
def pad(a):
    return (list(a)+[0]*(N+1))[:N+1]
one=pad([1])
v=pad([0,1])
def coeff(a,x):
    return [x*t%M for t in a]
def add(*a):
    return [sum(row)%M for row in zip(*a)]
def mul(a,b):
    return [sum(a[j]*b[i-j] for j in range(i+1))%M for i in range(N+1)]
def inv(a):
    w=[pow(a[0],-1,M)]
    for n in range(1,N+1):
        w.append(-w[0]*sum(a[n-i]*w[i] for i in range(n))%M)
    return w
def div(a,b):return mul(a,inv(b))
def shift(a):
    assert a[0]==0
    return a[1:]+[0]
def D(a):return [i*x%M for i,x in enumerate(a)]
def logD(a):return div(shift(D(a)),shift(a))
def sub(f,g):
    assert not g[0]
    y=coeff(one,f[N])
    for i in range(N-1,-1,-1):
        y=mul(g,y)
        y[0]=f[i]%M
    return y
def reverse(a):
    assert a[:2]==[0,1]
    z=[[0]*(N+1) for _ in range(N+1)]
    z[1][1]=1
    for j in range(2,N+1):
        for k in range(2,j+1):
            z[k][j]=sum(z[1][i]*z[k-1][j-i] for i in range(1,j+2-k))%M
        z[1][j]=-sum(a[k]*z[k][j] for k in range(2,j+1))%M
    return z[1]
def same(a,b,m=M,n=N-4):
    assert all((a[i]-b[i])%m==0 for i in range(n+1)),next((i,a[i]%m,b[i]%m) for i in range(n+1) if (a[i]-b[i])%m)
def ode():
    w=[0,1]; V=[0]
    for n in range(1,N+1):
        if n>1:w.append(sum(w[n-i]*(1-2*i)*V[i] for i in range(1,n))%M)
        V.append(sum(i*w[i]*w[n+1-i] for i in range(1,n+1))%M)
    W=[a*pow(288,i,M)%M for i,a in enumerate(w)]
    a=add(one,[-b*pow(288,i,M)%M for i,b in enumerate(V)])
    b2=coeff(shift(mul(mul(a,a),mul(W,W))),pow(288,-1,M))
    A=add(one,coeff(b2,3),mul(mul(a,a),add(coeff(one,-6),coeff(a,4))))
    z=coeff(add(one,A),pow(2,-1,M))
    U=add(one,coeff(mul(A,A),-1))
    G=coeff(div(shift(mul(a,add(coeff(D(W),2),coeff(W,-1)))),shift(U)),6)
    same(G,div(shift(D(z)),shift(mul(z,add(one,coeff(z,-1))))))
    X=coeff(div(U,mul(A,A)),pow(1728,-1,M))
    return A,z,G,X
def series():
    E4=one[:];E6=one[:]
    for d in range(1,N+1):
        for j in range(d,N+1,d):
            E4[j]=(E4[j]+240*d**3)%M
            E6[j]=(E6[j]-504*d**5)%M
    V=div(mul(E4,E4),E6)
    X=coeff(add(div(mul(E4,mul(E4,E4)),mul(E6,E6)),coeff(one,-1)),pow(1728,-1,M))
    return E4,V,X
def operators(yq,yX,q,Lam):
    K,_=kernel(N)
    count=0
    for r in (1,2,3):
        u,_=U_series(r,K,M)
        uy=[x*pow(288,i,M)%M for i,x in enumerate(u)]
        for y,c in ((yq,264),(yX,-720)):
            B=mul(sub(uy,y),logD(y))
            if y==yq:same(sub(B,q),div(uy,Lam))
            for p in ps:
                d1=288*(u[p]-u[1])%p
                d2=288**2*(u[2*p]-u[2])%p
                T=one[:]
                for j in range(p):
                    T=add(D(T),coeff(mul(B,T),-1))
                T=add(T,B)
                expected=pad([0])
                expected[p]=d1
                expected[2*p]=(d2+2*c*d1)%p
                same(T,expected,p,2*p)
                count+=1
    return count
def variation(n):
    # Constant and linear terms, propagated directly in the triangular matrix.
    b=[(0,0),(1,0),(0,-15)]+[(0,0)]*(n-2)
    for m in range(1,n+1):
        a,d=b[m]
        assert a==prod(2*(i+2)*i*i for i in range(1,m))
        if m>=2:
            assert Fraction(-d,a)==Fraction(m-7,4)+Fraction(3,2*m)+Fraction(3*m,2)*sum(Fraction(1,j*j) for j in range(1,m))
        if m==3:assert d==-984
        B=[(0,0)]
        for j in range(1,n+1):
            c=2*(j+1)*(j-1)**2
            e=6*(j+1)*(j-2)**2 if j>2 else 0
            B.append(((j-m)*b[j][0]+c*b[j-1][0],(j-m)*b[j][1]+c*b[j-1][1]-e*b[j-2][0]))
        b=B

from math import factorial

def next41(r,d,t,b):
    p=41
    m=r+p*(1+2*t)
    sigma=r*r*(r+1)*d
    v=[0];units=[0]
    for i in range(1,m):
        h=i
        c=0
        while h%p==0:
            h//=p
            c+=1
        v.append(v[-1]+c)
        units.append(h)
    loss=v[-1]-t
    M=p**(loss+2)
    w=[0,1]
    V=[0]
    sq=[0,0]; beta=[0];K=[0];half=(M+1)//2
    for j in range(1,m+1):
        if j>1:w.append(sum(w[j-i]*(1-2*i)*V[i] for i in range(1,j))%M)
        sq.append(sum(w[j+1-i]*w[i] for i in range(1,j+1))%M)
        V.append((j+1)*half*sq[j+1]%M)
        beta.append(sum(2*i*V[i]*sq[j+2-i]-V[i]*V[j+1-i] for i in range(1,j+1))*half%M)
        K.append(sum(sq[j+2-i]*w[i] for i in range(1,j+1))%M)
    z=[1]
    pp=[p**j%M for j in range(v[-1]+1)]
    for j in range(1,m):
        y=sum(pp[v[j-1]-v[i]]*z[i]*K[j-i] for i in range(j))
        u=m-j
        z.append(y*2*u*u*(u+1)*pow(units[j],-1,M)%M)
    c=sum(pp[v[-1]-v[i]]*z[i]*beta[m-i] for i in range(m))%M
    assert c%p**(loss+1)==0
    f=c//p**(loss+1)*factorial(t)*pow(sigma,-t,p)%p
    T=t-p*(f*pow(b,-1,p)%p)
    m3=(r+p*(1+2*T))%p**3
    print('r, m, F(T)/41 mod 41, T mod 1681, m mod 41^3',r,m,f,T%p**2,m3,flush=True)
    return m3


def main():
    if not __debug__:raise RuntimeError('Run with assertions')
    A,z,G,X=ode()
    E4,V,Xq=series()
    yX=reverse(X)
    yq=sub(yX,Xq)
    q=reverse(yq)
    same(sub(q,yq),v)
    same(sub(X,yq),Xq)
    same(yX,[0,1,-720],n=2)
    same(yq,[0,1,264,-1157076],n=3)
    assert V[1]==984 and gcd(984,264**2-264+8058)==246
    print('inverse coefficients, difference, joint quotient order',264,-720,V[1],246)
    # The 41-adic collision through the fourth power of the prime.
    g=lambda t:t*t-t+8058
    p=41
    def ev(a,t,m):return sum(w*pow(t,i,m) for i,w in enumerate(a))%m
    t=0
    for j in range(1,4):
        t,=[t+i*p**j for i in range(p) if not ev(Xq[2:],t+i*p**j,p**(j+1))]
    c=ev(yq[2:],t,p**4)
    assert c==ev(yX[2:],t,p**4) and t//p%p==12 and c%p==18 and g(c)//p%p==18
    print('q*, c*, g(c*) mod 41^4',t,c,g(c)%p**4)
    assert pow(8064,20,p)==40
    K,_=kernel(82)
    for h in [18,24]:
        r=(-h-1)%p
        u,_=U_series(r,K,p)
        assert ((u[p]-u[1])%p==0)==(h==18)==(pow(-h-2,20,p)==1)
        if h==18:assert (u[2*p]-u[2])%p==27
    print("m=-1-c mod 41, multipliers vanish only at c=18")
    rho,=[h for h in range(18,p**3,p) if g(h)%p**3==0]
    assert rho==13179
    m3=next41(22,27,32,19)
    n3=next41(38,17,22,10)
    assert (m3,n3)==(12773,64080)
    assert (m3+1+rho-g(c)+4*p**2)%p**3==0
    print("possible alpha residues from the two exceptional offsets mod 41^3",*((m-17)*pow(22,-1,p**3)%p**3 for m in (m3,n3)))
    F=sub([comb(6*i,3*i)*comb(3*i,i)*pow(432,-i,M)%M for i in range(N+1)],z)
    R2=mul(F,F)
    Lam=logD(q)
    same(mul(R2,R2),sub(E4,q))
    same(mul(Lam,R2),G)
    same(logD(X),div(G,coeff(A,-1)))
    same(logD(X),mul(sub(V,q),Lam))
    for p in ps:
        l=p//6
        H=sub(pad([(-1)**k*comb(l,k)*comb(l+k,k) for k in range(l+1)]),z)
        Fp=[F[j//p] if j%p==0 else 0 for j in range(N+1)]
        same(F,mul(H,Fp),p)
    print('period, differential identities and normalized Hasse transport through degree',N-4)
    print('rank-one operator checks through 2p',operators(yq,yX,q,Lam))
    variation(160)
    print('first variation through depth 160 OK')
if __name__=='__main__':main()
