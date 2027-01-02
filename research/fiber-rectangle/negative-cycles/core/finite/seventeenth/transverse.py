"""The two exceptional derivatives. Python 3.10+, NumPy, assertions enabled."""
from math import factorial, comb
from fractions import Fraction as Q
import numpy as np


def dot(x,y,M):
    if M==5113**3:
        b=2**24
        assert M<b*b and len(x)*b**2<2**63
        a,c=x&(b-1),x>>24
        d,e=y&(b-1),y>>24
        return int(a@d)+b*(int(a@e)+int(c@d))+b*b*int(c@e)
    return int(x@y)


def seed(n, M, native):
    # r[j] is [x^j] W/x, v[j] is [x^j] WW'/x.
    # For native dot products, inputs are nonnegative residues below M.
    if native and M!=5113**3:
        assert n*M*M < 2**63
    def vector():
        return np.zeros(n, dtype=np.int64 if native else object)
    r, sq, v, dv, h, K, beta = (vector() for _ in range(7))
    half = (M+1)//2
    def convolution(x,y,j):
        return dot(x[:j+1],y[j::-1],M)%M
    for j in range(n):
        r[j] = convolution(r,h,j-1) if j else 1
        sq[j] = convolution(r,r,j)
        v[j] = (j+2)*half*int(sq[j])%M
        dv[j] = (j+1)*int(v[j])%M
        h[j] = -(2*j+1)*int(v[j])%M
        K[j] = convolution(r,sq,j)
        beta[j] = (convolution(sq,dv,j)-half*convolution(v,v,j))%M
    return beta,K


def triangle(m,p,M,beta,K,mode,Z=0):
    """Return the scaled numerator, its t derivative and the last pivot pair."""
    assert m<p*p
    z, dz = (np.zeros(m,dtype=K.dtype) for _ in range(2))
    z[0] = 1
    piv=(1,0)

    def jet(j,c,d):
        # sum over i<j with p^floor((j-1)/p) numerator scaling
        a=b=0
        for g in range((j-1)//p+1):
            lo=g*p
            hi=min(lo+p,j)
            e=(j-1)//p-g
            x=c[j-hi:j-lo][::-1]
            y=d[j-hi:j-lo][::-1]
            a+=p**e*dot(z[lo:hi],x,M)
            if mode!="pivot":b+=p**e*(int(dz[lo:hi]@x)+int(z[lo:hi]@y))
        return a%M,b%M
    dK=np.array([i*int(x)%M for i,x in enumerate(K)],dtype=K.dtype)
    dB=np.array([i*int(x)%M for i,x in enumerate(beta)],dtype=K.dtype)
    if Z:
        t=1+p*Z
        def corr(v,e):
            return np.array([int(x)*pow(t,i-e,M)%M for i,x in enumerate(v)],dtype=K.dtype)
        K,beta,dK,dB=corr(K,0),corr(beta,0),corr(dK,1),corr(dB,1)
    for j in range(1,m):
        a,b=jet(j,K,dK)
        unit=j if j%p else j//p
        w=2*(m-j)**2*(m-j+1)*pow(unit,-1,M)%M
        z[j]=w*a%M
        dz[j]=w*b%M
        if j%p==0:piv=int(z[j]),int(dz[j])
        if mode=='sigma' and j==2*p:
            # with r=65, m=r+2p, the reduction of p*z_{2p} is sigma.
            assert piv[0]%p==0 and int(z[j])%p==0
            return int(z[j])//p%p
    return (*jet(m,beta,dB),*piv)



def evaluate(values,u):
    a=0
    for j in range(len(values)):
        a+=comb(u,j)*values[0]
        values=[b-a for a,b in zip(values,values[1:])]
    return a


def first():
    p=5113
    r=3788
    M=p*p
    beta,K=seed(p+r,M,True)
    for Z in range(2):
        dF=[]
        for T in range(2):
            a,b,c,d=triangle(r+p*T,p,M,beta,K,'first',Z)
            f=a*pow(c,-1,M)%M
            df=(b*c-a*d)*pow(c,-2,M)%M
            assert f%p==df%p==0 and f//p==(1979+774*T)%p
            dF.append(df//p)
            assert df//p==(3419-3409*T+2281*Z)%p
        print(p,'Z',Z,'derivatives, T=0,1:',*dF)
    # Get the constant of the translated quadratic by computing one extra digit.
    M=p**3
    beta,K=seed(2*p+r,M,True)
    F=[]
    for T in range(3):
        a,_,c,_=triangle(r+p*T,p,M,beta,K,'pivot')
        f=a*pow(c,-1,M)%M
        assert f%p==0 and (f//p-1979-774*T)%p==0
        F.append(f//p)
    print(p,'A(T,0) mod p^2, T=0,1,2:',*F)
    T0=1061
    assert evaluate(F,T0)%p**2==4471*p
    assert (3419-3409*T0)%p==1361
    assert 2*3697%p==2281
    report(p,r,1,T0,4471,774,1361,3697)


def second():
    p=83
    r=65
    gamma=Q(13,40)
    theta=Q(2*p,3*(p-1))
    assert 2*(Q(1,p-1)+gamma)<theta<1-gamma
    assert 5*gamma-theta*Q(r+p,2*p)>1
    beta,K=seed(r+2*p,p*p,True)
    sigma=triangle(r+2*p,p,p*p,beta,K,'sigma')
    assert sigma==6
    print(p,'sigma_0',sigma)
    T0=74
    F=[]
    for T in range(5):
        m=r+p*(1+2*T)
        M=p**(T+3)
        beta,K=seed(m,M,False)
        dF=[]
        for Z in range(4):
            a,b,_,_=triangle(m,p,M,beta,K,'second',Z)
            assert a%p**(T+1)==0 and b%p**(T+1)==0
            c=factorial(T)*pow(sigma,-T,p*p)
            f=a//p**(T+1)*c%(p*p)
            df=b//p**(T+1)*c%p
            if Z==0:F.append(f)
            assert f%p==(77+27*T)%p
            assert df==(60+22*T+30*T*T+6*Z)%p
            dF.append(df)
        print(p,'T',T,'derivatives, Z=0..3:',*dF)
    print(p,'A(T,0) mod p^2, T=0..4:',*F)
    assert evaluate(F,T0)%p**2==41*p
    assert (60+22*T0+30*T0*T0)%p==51
    report(p,r,2,T0,41,27,51,3)


def report(p,r,k,T0,U,V,W,X):
    Y=-U*pow(V,-1,p)%p
    Ycrit=(W**2*pow(4*X,-1,p)-U)*pow(V,-1,p)%p
    other=-W*pow(X,-1,p)%p
    assert W%p and other and Ycrit!=Y
    m=r+p*(k-1+k*(T0+p*Y))
    print(p,'quadratic [1,Y,Z,Z^2]:',U,V,W,X)
    print(p,'Y0, Ycritical, second Z:',Y,Ycrit,other)
    print(p,'candidate m:',m,'mod',k*p**3)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    second()
    first()
