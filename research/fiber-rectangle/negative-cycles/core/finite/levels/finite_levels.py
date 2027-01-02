"""Reproduce the cubic ratios, two stationary sums, and certified energy bounds.
All acceptance tests use integers or fractions. Original idea by Yuta Shibahara.
Research developed jointly by Yuta Shibahara and AI.
"""
from pathlib import Path
from math import gcd, factorial, isqrt
from fractions import Fraction as F
from decimal import Decimal, localcontext
from collections import Counter
import sys
import os

if not __debug__:
    raise RuntimeError("Leave assertions enabled")


def R(x):
    return (x-1)*(x-3)*(x-4)


def W(x):
    return (x-2)**2+2


def minimum(M):
    ell=2*(M//2)-1
    return 3*ell*(3*ell**2+1)//4


def grid(C,A=1):
    d0=2*C*(C*C+3*A*A)//((8 if A%2 and C%2 else 1)*(3 if C%3==0 else 1))
    J=F(d0*(A+C),2*C)
    L=F(d0*3*A*(C*C-A*A),2*C*(C*C+3*A*A))
    assert J.denominator==L.denominator==1 and gcd(gcd(int(J),int(L)),d0)==1
    return d0,int(J),int(L)


def ratio(C,x):
    D,J,L=grid(C)
    j=J+L*(x-3)
    assert 0<j<D
    return F(D-j,j)*F(C+1,C-1)*F(C+3,C-3)**(x-3)


def check_grids():
    # Enumerate ratios of odds directly, independently of the parametrization.
    # (j-2l)/(D-j+2l) * ((j+l)/(D-j-l))^2 == (j/(D-j))^3
    sol=[]
    for D in range(2,286):
        for j in range(1,D):
            j3=j**3
            dj3=(D-j)**3
            for l in range(1,min((j-1)//2,D-j-1)+1):
                if (j-2*l)*(j+l)**2*dj3==j3*(D-j+2*l)*(D-j-l)**2:
                    sol.append((D,j,l))
    classified=[]
    for C in range(4,16):
        for A in range(1,(C+2)//3):
            if gcd(C,A)!=1:continue
            D,J,L=grid(C,A)
            for t in range(1,285//D+1):
                classified.append((D*t,J*t,L*t))
    assert sorted(classified)==sol
    print("All exact tie triples up to 284 spins",len(sol))
    print("Minimum without input zero",sol[0][0]-1,"spins")
    for M in range(4,8):
        D,J,L=min((d,j,l) for d,j,l in sol if j>3*l and j+(M-3)*l<d)
        assert D==minimum(M)
        print("M",M,"spins",D-1,"edges",J-2*L,J,J+L)
    for C in [5,9,15,21,27,33]:
        D,J,L=grid(C)
        zeros=[]
        for j in range(1,D):
            # Take the positive L-th power to eliminate a rational exponent.
            logsign=(F(D-j,j)*F(C+1,C-1))**L * F(C+3,C-3)**(j-J)-1
            poly=R(3+F(j-J,L))
            assert (logsign>0)==(poly<0) and (logsign<0)==(poly>0)
            if logsign==0:zeros.append(j)
        assert zeros==[J-2*L,J,J+L]
        print("grid with",D-1,"spins",D-1,"adjacent ratios OK","ties",*zeros)
    for C,M in [(9,5),(15,7)]:
        print("X = 0 through",M,"ratios",*(ratio(C,x) for x in range(M+1)))
    for C in range(4,512):
        for A in range(1,(C+2)//3):
            if gcd(C,A)!=1:continue
            D,J,L=grid(C,A)
            assert 0<J-2*L<J<J+L<D
            M=3+(D-1-J)//L
            if J>3*L:
                assert D>=minimum(M)
    print("All reduced central fractions C < 512 OK")


def integrals():
    # Formal coefficient of q^2 in the scaled log ratio and two integrated barriers.
    # Coefficients by increasing powers of X.
    cubic=[-12,19,-8,1]
    def integral(poly,x):
        return sum(F(v*(x**(j+1)-1),j+1) for j,v in enumerate(poly))
    def mul(a,b):
        p=[0]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):p[i+j]+=x*y
        return p
    fix=mul(cubic,[F(17,3),F(-16,5),F(3,5)])
    print("V(3), V(4), U(3), U(4)",*[integral(p,x) for p in [cubic,fix] for x in [3,4]])
    assert integral(cubic,3)==F(8,3) and integral(cubic,4)==F(9,4)
    # Odd powers in atanh(a+d*(X-3)) minus K*d*(X-3).
    # d=q-4q^3/9+4q^5/27+O(q^7), a=q/3.
    for x in range(-8,11):
        y=F(3*x-8,3)
        u3=F(-4,9)*(x-3)
        c3=u3+(y**3-F(1,27)-(x-3))/3
        c5=F(4,27)*(x-3)+y*y*u3+(y**5-F(1,243)-(x-3))/5
        assert 3*c3==R(x)
        assert 3*c5+4*c3==sum(v*x**i for i,v in enumerate(fix))
    print("Cubic and quintic Taylor identities OK")


def stationary():
    for x in range(30):
        assert x*W(x-1)-2*W(x)==R(x)
    def poisson(poly):
        row=[poly(i) for i in range(8)]
        value=0
        for i in range(8):
            value+=F(2**i,factorial(i))*row[0]
            row=[b-a for a,b in zip(row,row[1:])]
        return value
    vals=tuple(poisson(g) for g in (R,lambda x:x*R(x),lambda x:R(x)**2,lambda x:2*W(x)))
    assert vals==(0,8,88,8)
    print("Poisson R, xR, R^2, 2W",*vals,"energy mean 4 variance 28")


def rates(i):
    return 2*W(i),i*W(i-1)


def shoot(x,l,N):
    # In coordinates scaled by the Poisson ground state. Drop site 0 for l=1.
    y={N+1:0,N:1}
    for i in range(N,l,-1):
        b,d=rates(i)
        y[i-1]=((b+d-x)*y[i]-b*y[i+1])/d
    b,d=rates(l)
    return (b+d-x)*y[l]-b*y[l+1],y


def enclosure(left,right,l,N=148,places=80):
    # Decimal arithmetic proposes a rational point. Only the subsequent
    # exact squared residual is used in the proof.
    with localcontext() as ctx:
        ctx.prec=places+38
        a,b=Decimal(left),Decimal(right)
        s=shoot(a,l,N)[0]>0
        assert s!=(shoot(b,l,N)[0]>0)
        for _ in range(4*ctx.prec):
            c=(a+b)/2
            if (shoot(c,l,N)[0]>0)==s:a=c
            else:b=c
        m=int(c*10**(places+10))
    point=F(m,10**(places+10))
    error,y=shoot(point,l,N)
    mass0=2**l
    last=rates(N+1)[1]
    # Norm of the test vector is at least sqrt(mass0)*abs(y[l]) in these units.
    error2=mass0*error**2+F(2**(N+1),factorial(N+1))*last**2
    den=10**places
    base=int(point*den)
    lo,hi=F(base,den),F(base+1,den)
    eps=min(point-lo,hi-point)
    assert left<=lo<point<hi<=right
    assert error2<eps**2*mass0*y[l]**2
    print("Dirichlet" if l else "First excitation","N =",N)
    print("lower",str(base)[:-places]+"."+str(base)[-places:].zfill(places) if base>=den else "0."+str(base).zfill(places))
    print("interval width 10^-"+str(places),"exact squared residual OK")
    return lo,hi


def penalty(t,N=48):
    err,y=shoot(t,1,N)
    # Solve (H_D-t)g=e_1 up to the last edge.
    g11=y[1]/err
    residual=F(2**N,factorial(N+1))*(rates(N+1)[1]/err)**2
    lo=t-12+72*g11
    hi=lo+72*residual/(F(19,20)-t)
    assert 0<lo<hi and hi-lo<F(1,10**34)
    return lo,hi


def histograms():
    sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"eighth"))
    import bounds
    cwd=Path.cwd()
    try:
        os.chdir(Path(bounds.__file__).resolve().parent)
        data=bounds.read()
    finally:
        os.chdir(cwd)
    E={p:len(a|b) for p,(a,b) in data.items()}
    assert len(E)==1227 and max(E.values())==7 and sum(ratio(15,x)>1 for x in E.values())==151
    t=F(11,20)
    lo,hi=penalty(t)
    assert F(818554,100000)<lo<hi<F(818555,100000)
    print("Penalty at 11/20 in (8.18554, 8.18555)")
    for cap in [1000,2500,5000,7500,10000]:
        hist=Counter(x for p,x in E.items() if p<=cap)
        L=sum(hist.values())
        up=0
        scale=10**49
        for j in range(max(hist)+1):
            a,b=2*hist[j],(j+1)*hist[j+1]
            up+=W(j)*(a+b-2*F(isqrt(a*b*scale**2),scale))
        up/=L
        down=up-F(2*sum(W(j) for j in range(max(hist)+1)),scale*L)
        lower=max(F(0),(t-up)/hi)
        if cap==10000:
            assert F(29562665,10**8)<down<up<F(29562666,10**8)
            assert lower>F(31,1000)
        assert int(down*10**8)==int(up*10**8)
        print("p <=",cap,"hist",*[hist[i] for i in range(8)],"energy floor x10^8",int(down*10**8),
              "lower bound for zero count", -((-lower*L)//1))


if __name__=="__main__":
    check_grids()
    integrals()
    stationary()
    a,b=enclosure(2,4,0)
    c,d=enclosure(0,2,1)
    assert c>F(19,20)
    histograms()
