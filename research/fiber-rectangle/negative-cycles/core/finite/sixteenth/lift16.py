"""Check the norm classification through the third digit.
Polynomial coefficients in ascending order. No CAS is used.
"""
from math import comb
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'eleventh'))
from layers import kernel
p=41
cases={1:3,3:6,9:28,27:14,39:30}

def trim(f):
    while f and f[-1]==0:f.pop()
    return f
def red(f,M=p):
    return trim([x%M for x in f])
def add(x,y,k=1):
    h=x+[0]*max(0,len(y)-len(x))
    for i,a in enumerate(y):h[i]+=a*k
    return trim(h)
def mul(x,y):
    if not x or not y:return []
    z=[0]*(len(x)+len(y)-1)
    for i,a in enumerate(x):
        if a:
            for j,b in enumerate(y):z[i+j]+=a*b
    return trim(z)
def scale(x,k):
    return trim([k*a for a in x])
def div(x,y):
    x=red(x)
    y=red(y)
    assert y
    d=pow(y[-1],-1,p)
    q=[0]*max(0,len(x)-len(y)+1)
    while len(x)>=len(y):
        i=len(x)-len(y)
        c=q[i]=x[-1]*d%p
        for j,a in enumerate(y):x[i+j]=(x[i+j]-c*a)%p
        trim(x)
    return trim(q),x
def exact(x,y):
    q,r=div(x,y)
    assert not r
    return q
def rem(x,y):
    return div(x,y)[1]
def gcd(x,y):
    while y:x,y=y,rem(x,y)
    return red(scale(x,pow(x[-1],-1,p)))
def inv(x,y):
    if len(y)==1:return []
    a,b=y,rem(x,y)
    u,v=[],[1]
    while b:
        q,r=div(a,b)
        a,b=b,r
        u,v=v,red(add(u,mul(q,v),-1))
    assert len(a)==1
    z=rem(scale(u,pow(a[0],-1,p)),y)
    assert rem(mul(x,z),y)==[1]
    return z
def digit(x,d):
    assert all(a%d==0 for a in x)
    return red([a//d for a in x])
def shift(x,c,j):
    return sum(comb(i,j)*pow(c,i-j,p**3)*x[i] for i in range(j,len(x)))%p**3
def jet(m,k,K,B):
    # p-scaled reversal. Pack polynomials with no carries in the dot products.
    M=p**k
    v=[0]*m
    unit=1
    units=[1]*m
    for j in range(1,m):
        t=j
        v[j]=v[j-1]
        while not t%p:
            t//=p
            v[j]+=1
        units[j]=t
        unit=unit*t%M
    W=(m*M*M).bit_length()
    mask=(1<<W)-1
    assert all(2*B[i]%(i+1)==0 for i in range(1,m+1))
    beta=[0]+[(2*B[i]//(i+1))*pow(2,-1,M)%M for i in range(1,m+1)]
    z=[1]
    for j in range(1,m+1):
        h=0
        for i in range(j-1,-1,-1):
            e=v[j-1]-v[i]
            if e>=k:break
            a=(K[j-i] if j<m else beta[j-i])
            h+=(z[i]*(a*p**e%M))<<((j-i-1)*W)
        c=(2*(m-j)**2*(m-j+1)*pow(units[j],-1,M) if j<m else (m+1)*unit*pow(4,m-1,M))%M
        x=[c*((h>>(W*l))&mask)%M for l in range(j)]
        assert h>>(W*j)==0
        if j==m:return trim(x)
        z.append(sum(a<<(W*l) for l,a in enumerate(x)))
def choose(c,den,A):
    return rem(mul(c,inv(den,A)),A)

def lift4(f,A,U):
    U2=mul(U,U)
    U4=mul(U2,U2)
    R=digit(add(f,mul(A,U4),-1),p)
    D=choose(R,U4,A)
    b=exact(add(R,mul(U4,D),-1),scale(mul(A,U2),2))
    A1=add(A,D,p)
    V=add(U2,b,p)
    R2=digit(add(f,mul(A1,mul(V,V)),-1),p*p)
    z=choose(scale(R2,-1),scale(A,3),U2)
    assert U[:2]==[0,0] and U[2]
    H=U[2:]
    assert not rem(z,[0,0,0,0,1])
    b0=rem(scale(b,7*pow(6,-1,p)),H)
    delta=exact(add(z,mul(b0,b0),-1),H)
    b1=choose(delta,scale(b0,2),H)
    y=red(add(b0,mul(b1,H)))
    y=add(y,mul(mul(H,H),choose(scale(y,-1),mul(H,H),[0,0,0,0,1])))
    h=rem(y,U2)
    assert not rem(add(z,mul(h,h),-1),U2)
    R3=red(add(R2,mul(A,mul(h,h)),3))
    J=choose(R3,U4,A)
    c=exact(add(R3,mul(U4,J),-1),scale(mul(A,U2),2))
    A2=add(A1,J,p*p)
    V=add(V,c,p*p)
    final=mul(A2,add(mul(V,V),mul(h,h),-3*p*p))
    assert not red(add(f,final,-1),p**3)
    return A2,V,h

def derivative(x):
    return red([i*a for i,a in enumerate(x)][1:])

def run():
    if not __debug__:raise RuntimeError()
    K,B=kernel(max(cases)+6*p)
    print('r t0 degA degM value/p(q=2) trace norm discriminant sqrtD degrees-of-lift4')
    for r,t0 in cases.items():
        F={q:jet(r+q*p,3,K,B) for q in (0,1,2,4,6)}
        A=red(F[0])
        U=exact(F[1],A)
        assert len(A)==r and gcd(A,derivative(A))==gcd(A,U)==[1]
        assert len(U)==41 and shift(U,t0,0)%p==0 and shift(U,t0,1)%p
        expected=A
        for q in range(7):
            if q in F:assert expected==red(F[q])
            expected=red(mul(expected,U))
        test=shift(F[2],t0,0)
        assert test%p==0 and test//p%p
        A2,V,h=lift4(F[4],A,U)
        g=[shift(F[6],t0,j) for j in range(7)]
        assert all(g[j]%p**3==0 for j in range(2)) and all(g[j]%p**2==0 for j in range(4))
        assert not g[4]%p and not g[5]%p
        s=pow(g[6],-1,p)
        tr=g[4]//p*s%p
        n=g[2]//(p*p)*s%p
        D=(tr*tr-4*n)%p
        root=next(a for a in range(1,21) if a*a%p==D)
        print(r,t0,len(A)-1,len(U)-1,test//p%p,tr,n,D,root,*(len(y)-1 for y in (A2,V,h)))

if __name__=='__main__':run()
