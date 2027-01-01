"""Exact coefficient checks and separate numerical limit experiment.

Python 3.10+, standard library and mpmath. Keep assertions enabled.
"""
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path
import sys

import mpmath as mp

if not __debug__:
    raise RuntimeError("Enable assertions")
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'rectangleperiods'))
from check import recurrence


def mul(a,b):
    n=min(len(a),len(b))
    return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(n)]


def coeffs(N):
    y=[0]+[comb(2*n,n)//(n+1) for n in range(N+1)]
    d=mul([(2**n-1)*y[n] for n in range(N+1)],y[1:])
    d2=mul(d,d)
    # c = d * (9-d^2)/(1-d^2)
    c=[0]*(N+1)
    for n in range(1,N+1):
        c[n]=9*d[n]+sum(d2[i]*(c[n-i]-d[n-i]) for i in range(1,n+1))
    J=[64*u for u in mul(c,c)]
    J[0]=1728
    assert J[:5]==[1728,0,5184,41472,289152]
    assert all(a>0 and a%64==0 for a in J[2:])
    A=[Q(1)]+[Q(0)]*N
    B=[Q(0)]*(N+1)
    # Accumulate powers of d starting at the actual minimum degree.
    z=[1]+[0]*N
    f=[Q(1),Q(1)]
    for j in range(1,N+1):
        z=mul(z[:-1],d[1:N-j+2])
        if j>=2:
            f.append(f[j-2]*Q((2*j-3)**2,4*j*(j-1)))
        out=A if j%2==0 else B
        for i,v in enumerate(z):
            out[i+j]+=f[j]*v
    assert (A[2],B[2],A[3],B[3])==(Q(1,8),4,1,Q(19)+Q(3,8))
    for n in range(1,N+1):
        assert sum(comb(n-1,i-1)*(-4)**(n-i)*J[i]
                   for i in range(1,n+1))==0 if n%2 else True
        for seq,sg in ((A,1),(B,-1)):
            assert sum(comb(n-1,i-1)*8**(n-i)*(-1)**i*seq[i]
                       for i in range(1,n+1))==sg*seq[n]
    print("J and period reflection coefficients through",N,"PASS")
    return J,A,B


def hankel(J):
    count=0
    for h in ([Q(J[n+2]-4*J[n+1],5184) for n in range(len(J)-2)],
              [Q(J[n+2],5184*(n+1)) for n in range(len(J)-2)]):
        assert h[0]==1 and h[1]==4
        for n in range(1,len(h),2):
            assert not sum(comb(n,i)*(-4)**(n-i)*h[i] for i in range(n+1))
        v=h
        while v:
            assert min(v)>0
            count+=len(v)
            v=[8*a-b for a,b in zip(v,v[1:])]
        for start in (0,1,2,7):
            mat=[[h[start+i+j] for j in range(14)] for i in range(14)]
            for i in range(14):
                assert mat[i][i]>0
                for j in range(i+1,14):
                    r=mat[j][i]/mat[i][i]
                    for k in range(i+1,14):
                        mat[j][k]-=r*mat[i][k]
    print("Interval inequalities:",count,"and two families of shifted minors PASS")


def traces():
    def tr(p,x):
        return p-sum((y*y-j*(j-1)*(j-x))%p==0
                     for j in range(p) for y in range(p))
    assert tr(5,3)==2
    assert [tr(17,x) for x in (3,14,12,5)]==[-6,2,6,2]
    for x in (3,14):
        assert (2*x*x-1)%17==0
    assert 3*12%17==2 and 4*5%17==3
    print("p=17 traces: lambda=3,14,12,5:",*[tr(17,x) for x in (3,14,12,5)])
    for p in range(3,402,2):
        v=p*p+2*p-1
        b,c,t=Q(p-1,v),Q(2*p,v),Q(p*(p*p-1),v*v)
        assert b*(1-b)==t and c*(1-c)==2*t and c<Q(1,2)
        x=1-b/c
        assert x==Q(p+1,2*p)
        j=256*(1-x+x*x)**3/(x*(1-x))**2
        assert j==Q(64*(3*p*p+1)**3,p*p*(p*p-1)**2)
        if p==3:
            assert (b,c,t,j)==(Q(1,7),Q(3,7),Q(6,49),Q(21952,9))
        if all(p%i for i in range(2,p)):
            assert j.denominator%(p*p)==0 and j.numerator%p!=0
    print("200 rational lattice specializations PASS")


def movement(J,depth):
    vals=recurrence(3,5,depth)
    assert vals[2]==J[2]//3
    bad=[]
    for m in range(5,depth+1):
        L=vals[m-1]
        n=m-3
        C=Q(6*(m-2)*(3*m-4)*factorial(m-1)**2*factorial(m+1),
            m*(2**(m-2)-1))
        assert C*2**(n+2)<36*factorial(m)**3
        delta=L/C
        if abs(delta)<=2**(n+2):
            bad.append(m)
            v=Q(J[n+2],5184*(n+1))
            print("m",m,"n",n,"v",v,"zero target",v+delta)
            if n==2:
                assert v+delta>32
            if n==3:
                assert v+delta!=12*Q(J[4],5184*3)-128
        else:
            assert abs(delta)>2**(n+2)
    print("Inside the coarse Chebyshev distance window (m=5..%d):"%depth,bad)
    assert bad==[5,6]
    assert min(abs(vals[m-1])-36*factorial(m)**3 for m in range(7,depth+1))>0
    print("All m=7..%d clear the larger 36*(m!)^3 threshold."%depth)


def limits(A,B):
    mp.mp.dps=70
    def real(x):
        return mp.mpf(x.numerator)/x.denominator
    om=mp.gamma(mp.mpf(1)/4)**2/(4*mp.sqrt(mp.pi))
    ps=mp.pi/(4*om)
    x=1/mp.sqrt(2)
    l=x-1
    k=x/(4*(1+x)**2)
    P=lambda s:(2*s-1)/(s*(1-s))
    Q0=1/(4*x*(1-x))
    H=l*Q0*(k+l*l*P(x)/3)
    I=k+l*k*P(x)+l**3*(mp.diff(P,x)+P(x)**2+Q0)/6
    def fig(a):
        return mp.nstr(a,16)
    print("Numerical check only. Four limits via elliptic derivatives")
    vals=[]
    for G in (mp.ellipk,lambda s:mp.ellipk(1-s)):
        f,g=G(x),mp.diff(G,x)
        c,e=l*g,H*f+I*g
        vals.append((c,e))
        print(fig(c),fig(e))
        assert abs(e-(k*g+l*k*mp.diff(G,x,2)+l**3/6*mp.diff(G,x,3)))<mp.mpf('1e-60')
    (a,b),(c,e)=vals
    delta=a*e-c*b
    assert delta>0 and abs(delta-l*H*mp.pi*Q0)<mp.mpf('1e-60')
    assert abs(64*(3+(2*x-1)**2)**3/(1-(2*x-1)**2)**2
               -(2432+384*mp.sqrt(2)))<mp.mpf('1e-60')
    R=-c/a
    print("limit of ratios",fig(R),"first correction",fig(3*delta/(2*a*a)))
    for n in range(1,len(A)):
        u,v=real(A[n])*om,real(B[n])*ps
        assert u+v>0 and u-v<0
        if n not in (16,32,64,128,160):
            continue
        norm=-real(Q(2**n*comb(2*n,n),2*n-1))
        s,t=(u+v)/norm,(u-v)/norm
        r=-t/s
        assert r>R
        print("n",n,"R_n",fig(r),"n*(R_n-R)",fig(n*(r-R)))
        assert abs(s-a+3*b/(2*n-3))<2/n**2
        assert abs(t-c+3*e/(2*n-3))<2/n**2
    print("Quench periods",*[fig(2*mp.ellipk(real(v))) for v in
                                (Q(1,2),Q(2,3),Q(1,3),Q(3,4))])


if __name__=='__main__':
    traces()
    J,A,B=coeffs(160)
    hankel(J)
    movement(J,160)
    limits(A,B)
    print("PASS")
