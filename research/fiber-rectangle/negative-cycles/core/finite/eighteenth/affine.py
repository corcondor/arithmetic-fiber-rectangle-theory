"""Affine curvature, pole test and original integer. Python 3.10+."""
from math import factorial
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"thirteenth"))
from curvature import direct
if not __debug__:
    raise RuntimeError("Enable assertions")

def f(r):
    return 2*r*r*(r+1)

def data(n):
    # Over Z. Store twice beta.
    w=[0,1]; v=[0]
    for j in range(1,n+1):
        if j>1:
            w.append(sum(w[j-i]*(1-2*i)*v[i] for i in range(1,j)))
        v.append(sum(i*w[i]*w[j+1-i] for i in range(1,j+1)))
    sq=[sum(w[i]*w[j-i] for i in range(1,j)) for j in range(n+2)]
    k=[0]+[sum(w[i]*sq[j+2-i] for i in range(1,j+1)) for j in range(1,n+1)]
    b=[0]+[sum((2*i*sq[j+2-i]-v[j+1-i])*v[i] for i in range(1,j+1))
           for j in range(1,n+1)]
    return k,b

def integers(k,b):
    h=[(j+1)*x//2 for j,x in enumerate(b)]
    assert all(2*x==(j+1)*b[j] for j,x in enumerate(h))
    L=[0,h[1]]
    for n in range(1,len(k)-1):
        for j in range(len(k)-1,n,-1):
            h[j]=(j-n)*h[j]+2*(j+1)*sum(i*i*k[j-i]*h[i] for i in range(n,j))
        L.append(4**n*h[n+1])
    return L

def connection(p,r,k,beta,L):
    n=2*p
    u=[0]; v=[0]; w=[0]; g=[1]
    for j in range(1,n+1):
        def t(a):
            return (j*a[j]+f(r)*sum(u[i]*a[j-i] for i in range(1,j)))%p
        u.append(sum(k[i]*g[j-i] for i in range(1,j+1))%p)
        v.append(t(u))
        w.append(t(v))
        g.append((-(6*r*r+4*r)*u[j]+(6*r+2)*v[j]-2*w[j])%p)
    def R(a):
        return [((i-r)*x+f(r)*sum(u[j]*a[i-j] for j in range(1,i+1)))%p
                for i,x in enumerate(a)]
    one=[1]+[0]*n
    b=[sum(g[i-j]*beta[j] for j in range(1,i+1))%p for i in range(n+1)]
    a,c=R(one),b
    for _ in range(p-1):
        a,c=R(a),R(c)
    gamma=[(x-y)%p for x,y in zip(a,R(one))]
    C=[(x-y)%p for x,y in zip(b,c)]
    s=L[r]*pow(4**(r-1)*factorial(r-1)*(r+1),-1,p)%p
    assert not any(C[:r]) and C[r]==s
    assert (-4**(r+1)*factorial(r)**2*C[r]*(r+1)+16*r*factorial(r)*L[r])%p==0
    assert R(C)==[-sum(gamma[j]*b[i-j] for j in range(0,i+1,p))%p for i in range(n+1)]
    d=direct(p,r,n)
    assert gamma==[(-f(r)*d[i//p-1])%p if i in (p,2*p) else 0 for i in range(n+1)]
    return d,s


def returns(p,r,k):
    # Solve B(x^r F)=0 between resonances. At a resonance set F_i=0.
    F=[1]
    a=[]
    for i in range(1,2*p+1):
        h=sum(k[i-j]*f(r+j)*F[j] for j in range(i))%p
        if i%p:
            F.append(-h*pow(i,-1,p)%p)
        else:
            a.append(h)
            F.append(0)
    return a

def consistent(p,r,k,beta,blocks):
    # Eliminate regular coefficients. Each earlier resonance gets one variable.
    start=min(0,r-blocks*p)
    Y=[]; equations=[]
    for i in range(start,r+1):
        z=[0]*blocks+[beta[i] if i>=0 else 0]
        for j,y in enumerate(Y,start):
            q=k[i-j]*f(j)%p
            for l,t in enumerate(y):
                z[l]=(z[l]+q*t)%p
        if (r-i)%p:
            Y.append([x*pow(r-i,-1,p)%p for x in z])
        else:
            equations.append(z)
            if i<r:
                a=[0]*(blocks+1)
                a[(i-start)//p]=1
                Y.append(a)
    for j in range(blocks):
        a=next((z for z in equations if z[j]),None)
        if a is None:
            continue
        equations.remove(a)
        for z in equations:
            q=z[j]*pow(a[j],-1,p)
            z[:]=[(x-q*y)%p for x,y in zip(z,a)]
    return all(not z[-1] for z in equations)

if __name__=="__main__":
    primes=(5,7,11,13,17,19,23,29,31,37,41,43,47)
    K,beta2=data(3*max(primes))
    L=integers(K,beta2)
    assert L[1:7]==[1,-36,1728,144000,35500032,4090576896]
    print("L_1 to L_8",*L[1:9])
    rows=units=0
    counts=[0,0,0]
    for p in primes:
        k=[x%p for x in K]; beta=[x*pow(2,-1,p)%p for x in beta2]
        for r in range(1,p-1):
            rows+=1
            d,s=connection(p,r,k,beta,L)
            A=returns(p,r,k)
            assert (A[0]-f(r)*d[0])%p==0,(p,r,d,A)
            if not A[0]:
                assert (A[1]-f(r)*d[1])%p==0
            if s:
                units+=1
                for j in (0,1,2):
                    assert consistent(p,r,k,beta,j)==any(d[:j]),(p,r,j,d,A,s)
                assert any(d)==(L[r+2*p]%p**2!=0)
                pole=next((i*p-r for i,x in enumerate(d,1) if x),None)
                counts[0 if d[0] else 1 if d[1] else 2]+=1
                if (p,r) in ((5,3),(7,1),(11,6),(13,5),(17,1),(17,2),(41,1)):
                    print("p r",p,r,"delta",*d,"returns",*A,"C_r",s,"pole",pole or ">2p-r or absent")
    print("curvature and return tests",rows,"unit rows",units)
    print("pole p-r / 2p-r / no solution within bound",*counts)

