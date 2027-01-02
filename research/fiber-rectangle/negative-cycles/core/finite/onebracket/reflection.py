"""Exact recovery of a mixed response from equal-weight Ihara brackets.

Uses marked.py (python-flint), grid.py (independent Catalan insertion).
In the interpolation, only ordinary scalar observations on bracket words
are supplied. The hidden symbol is used as a separate check afterwards.
"""
from fractions import Fraction as Q
from math import comb, factorial, prod
from marked import sym,depth,excess,val
from grid import value,mark

if not __debug__:
    raise RuntimeError('Tests require assertions enabled.')

def word(D,E,r):
    H=E
    for _ in range(r-1):
        H=(D,H)
    return H

def interpolate(rows,t):
    return sum(Q(y)*prod(Q(t-a,x-a) for a in rows if a!=x)
               for x,y in rows.items())

def output(r,K,f,J,t):
    M=K+2*r-2
    return Q((-1)**(r+1)*2**r*factorial(r)*M*t,r+t)*(t*f+J)

def scalar(U,G):
    return sum(c*val((G,F),((1,0),)*(depth(F)+depth(G)))
               for c,F in U)

def test(U,report=False):
    F=U[0][1]
    r=depth(F)
    delta=excess(F)
    K=2*r+delta
    M=K+2*r-2
    X=(r+1)**2
    assert all((depth(B),excess(B))==(r,delta) for _,B in U)
    W={-1:0}
    for j in range(r+1):
        W[j]=scalar(U,2*j+2)*2**r
        assert W[j]==sum(c*value((2*j+2,B)) for c,B in U)
    L=Q(sum((-1)**(r+1-i)*comb(r+1,i)*W[i-1] for i in range(r+2)),
        2*M*(X-1)**(r+1))
    f=L/2**(r-1)
    Jabs={0:0,1:r*f,-r:r*f}
    for s in range(1,K-1):
        line={}
        for j in range(0 if s==1 else 1,r if s==1 else r+1):
            G=word(2,2+2*j,s)
            g,Jg=sym(G)
            assert g
            m=4*s+2*j-2
            obs=scalar(U,G)
            if s==1: assert obs*2**r==W[j]
            line[m+2]=Q(M*f*int(Jg(r,delta))+(r*m-s*M)*f*g-obs,m*g)
        Jabs[s+1]=interpolate(line,0)
    assert len(Jabs)==K+1
    # Exact comparison after all observations have been taken
    assert L==sum(c*value(B) for c,B in U)
    jpoly=sum(c*sym(B)[1] for c,B in U)
    for t in range(0,K+4):
        j=interpolate(Jabs,t)
        assert j==int(jpoly(t-1,4-4*t))
        if t<=3:
            assert j==sum(c*mark(B,t-1,4-4*t) for c,B in U)
    q1=output(r,K,f,Jabs[1],1)
    q2=output(r,K,f,Jabs[2],2)
    poly={j:W[j]-2*M*X**(j+1)*L for j in W}
    extrap=interpolate(poly,-2)+Q(2*M*L,X)
    assert q2==Q((-1)**(r+1)*factorial(r)*M,r+2)*(extrap+2*L*(6*r+2+delta-Q(M,X)))
    if not L:
        assert extrap==sum((-1)**(i+1)*comb(r+1,i+2)*W[i] for i in range(r))
        print('W(-2)',extrap)
    assert q1==(-1)**(r+1)*2*M*factorial(r)*L
    v=[output(r,K,f,interpolate(Jabs,t),t) for t in range(K+1)]
    LC=sum((-1)**(K-i)*comb(K,i)*v[i] for i in range(K+1))/factorial(K)
    print('r,K,L,Q1,Q2,LC',r,K,L,q1,q2,LC)
    if report:
        print('W',*(W[j] for j in range(r+1)))
        assert L==0 and q2==477453312 and LC==2499840
    return q2

def reflect(D,E,r):
    F=word(D,E,r)
    f,J=sym(F)
    d=excess(F)
    K=d+2*r
    # Grid large enough for equality as polynomials.
    assert J.total_degree()<=K and all(y<r for x,y in J.to_dict())
    for y in range(r):
        assert J(0,y)==r*f==J(-r-1,y)
        for s in range(K+1):
            assert J(s,y)==J(-r-1-s,8-d-y)
    assert J(-1,4)==J(-r,4-d)==0

def narrow(r,E):
    F=word(2,E,r)
    M=4*r+E-4
    X=(r+1)**2
    W=[0]+[value((2*j+2,F)) for j in range(r-1)]
    B=(r-1)*(2**(E+1)-2)-3*E*r+6
    D=B-(E-2)*factorial(r+1)*(r==E)
    C=2**(2*r-2)*factorial(r)*(r+2)*factorial(r-1)*D
    Y=sum((-1)**(r-1-i)*comb(r-1,i)*W[i] for i in range(r))
    L=Q(Y-factorial(r-1)*C,2*M*(X-1)**(r-1))
    f=L/2**(r-1)
    line={}
    for j,w in enumerate(W[1:]):
        line[4+2*j]=Q(f*(M*X**(j+1)+r*(2*j-2)+4-E)-Q(w,2**r),2*j+2)
    q2=output(r,M-2*r+2,f,interpolate(line,0),2)
    assert L==value(F)
    assert q2==output(r,M-2*r+2,f,mark(F,1,-4),2)
    print('reduced probes r,E,L,Q2',r,E,L,q2)

if __name__=='__main__':
    for D,E in [(2,4),(2,6),(4,2),(4,8),(6,4),(4,10)]:
        for r in range(1,10):
            reflect(D,E,r)
    print('Polynomial reflections verified in 54 cases.')
    for F in [word(2,4,r) for r in range(2,6)]+[word(4,2,3),word(2,6,3)]:
        test([(1,F)])
    test([(77,word(2,6,3)),(-157,word(4,2,3))],True)
    for E in (4,6,8):
        for r in range(E,9):
            narrow(r,E)
    print('Recoveries agree with the independent grid.')
