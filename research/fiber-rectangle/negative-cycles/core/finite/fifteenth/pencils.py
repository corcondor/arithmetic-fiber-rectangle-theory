"""Exact two-polynomial projection via the triangular Euler recurrence."""
from math import factorial, isqrt
from pathlib import Path
import sys
base=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(base/'eleventh'))
from layers import kernel, U_series, f

def cut(p,K):
    a=[1]
    for j in range(1,p+3):
        a.append(-sum(K[i+1]*a[j-i] for i in range(1,j+1))%p)
    return (6*a[p+1]+24*a[p]-a[p+2]-99)%p

def coefficient(p,r,K,t):
    b=[0]+[f(r-i)*pow(i*t,-1,p)%p for i in range(1,p)]
    z=[1]
    for i in range(1,2*p+1):
        c=sum(z[d]*K[i-d] for d in range(i))%p
        z.append(c*b[i%p]%p)
        if i==p: a=c
    # Trace of (I - B C0)^-1 B C1 on indices 1..p-1
    tr=0
    for j in range(1,p):
        if not b[j]:continue
        y=[b[j]]
        for u in range(1,p-j):
            y.append(b[j+u]*sum(y[d]*K[u-d] for d in range(u))%p)
        tr+=sum(x*K[p-i] for i,x in enumerate(y))
    factor=4*r*pow(t,p-3,p)
    return factor*a%p,factor*(c-a*tr)%p

def poly(p,vals):
    # Recover the unique polynomial of degree at most p-2 on the nonzero field.
    out=[-sum(v*pow(i,-j,p) for i,v in enumerate(vals,1))%p for j in range(p-1)]
    assert not out.pop()
    return out

def gcd(p,x,y):
    def norm(a):
        while a and not a[-1]:a.pop()
        return [(u*pow(a[-1],-1,p))%p for u in a]
    x,y=norm(x[:]),norm(y[:])
    while y:
        while len(x)>=len(y):
            c=x[-1]
            for i in range(len(y)):x[~i]=(x[~i]-c*y[~i])%p
            while x and not x[-1]:x.pop()
        x,y=y,norm(x)
    return x

def paths(p,r,K):
    # Reversed compositions with formal deformation parameter.
    z=[[1]]
    for d in range(1,p+1):
        c=[0]*d
        for n in range(1,d+1):
            for j,t in enumerate(z[d-n]):
                c[j+n-1]+=t*K[n]
        if d==p:return [a%p for a in c]
        z.append([f(r-d)*pow(d,-1,p)*a%p for a in c])

def main():
    if not __debug__:raise RuntimeError('Run with assertions')
    n=101
    kernel0,_=kernel(2*n)
    assert kernel0[1:6]==[1,-3,33,-748,28386]
    count=tot=0
    print('p r gcd (ascending) of the first two coefficients of the minor, when nonconstant')
    for p in range(5,n+1):
        if any(p%i==0 for i in range(2,isqrt(p)+1)):continue
        K=[v%p for v in kernel0[:2*p+1]]
        for r in range(1,p-1):
            if p>31 and r>1: break
            c=paths(p,r,K)
            assert c[:2]==[0,0] and (c[2]*4*r-33)%p==0
            assert (c[3]*32*r-11*(49*r+308))%p==0
            if p==11:
                assert c[4] and (c[4]*4*r*288-K[5]*(-5*r*r-13*r+30))%p==0
            vals=[coefficient(p,r,K,t) for t in range(1,p)]
            P,Q=[poly(p,v) for v in zip(*vals)]
            assert P==[4*r*x%p for x in c[2:]]
            assert Q[0]==cut(p,K)
            G=gcd(p,P,Q)
            if len(G)>1:print(p,r,G,flush=True)
            for t,(a,b) in enumerate(vals,1):
                if p>31 and t>1 and a: continue
                L=[0]+[K[i]*pow(t,i-1,p)%p for i in range(1,2*p+1)]
                U,_=U_series(r,L,p)
                x,y=[(U[j*p]-U[j])%p for j in (1,2)]
                assert (a*t*t-4*r*x)%p==0
                if not a:assert (b*t**(p+2)-4*r*y)%p==0
                tot+=1
            count+=1
    print('p,r polynomials',count,'original U evaluations',tot)

if __name__=='__main__':main()
