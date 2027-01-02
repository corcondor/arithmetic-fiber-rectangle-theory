"""Two precomputed powers in the depth-one readout, using exact fractions.

Run with python -B decode.py. No use of the unrecovered grid
scalar in the computation of the top coefficients. The original
Ihara grid is a separate reference implementation.
"""
from fractions import Fraction as Q
from math import comb, prod, factorial
from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1] / 'onebracket'))
from grid import value, mark, gap, ev, power
if not __debug__:
    raise RuntimeError("Use assertions")


def nabla(col):
    return sum((-1)**i*comb(len(col)-1,i)*c for i,c in enumerate(col))


def top(r,D,E,n=2):
    """Leading two powers of J_r(n,q) - r*f_F from (5) of proof.md."""
    assert r>=2 and n>=2 and D!=E
    k,T=r-1,E-D
    M=k*(D+2)+E
    A=lambda t: t**D-1
    R=lambda t: Q(t**E-1,A(t))
    u=Q(0)
    col,second,third,hhs=[],[],[],[]
    sc=0
    P=1
    for t in range(n,n+r):
        a=A(t)
        P*=a
        R0=R(t)
        H=D*(u+Q(t**D+t,a))
        col.append(R0)
        sc+=H
        second.append(Q(E*(t**E+t),a)-H*R0)
        if t<n+r-1:
            h=Q(2*(t**D-2**D),a*A(t+1))
            hh=Q(2*(t**E-2**E),a*A(t+1))
            S=hh-h*R0+u*(R0-R(t+1))
            hhs.append(h)
            third.append(T*R0-D*S)
            u-=h
    C=nabla(col)
    B=(sc+(D+2)*comb(r,2))*C+nabla(second)+k*nabla(third)+E*nabla(hhs)
    ans=P*C,P*(B-M*C)
    assert all(a.denominator==1 for a in ans)
    return tuple(map(int,ans))


def coeff(r,terms):
    k=r-1
    a=b=0
    for weight,D,E in terms:
        c,d=top(r,D,E)
        a+=weight*c
        b+=weight*d
    return -(1<<(2*r))*a,-(1<<(2*r-1))*(b+2*k*a)


def interp(col,t):
    if t in col:
        return col[t]
    return sum(c*prod(Q(t-y,x-y) for y in col if y!=x) for x,c in col.items())


def divided(col):
    return sum(Q(c,prod(x-y for y in col if y!=x)) for x,c in col.items())


def reconstruct(r,M,pp,tests,known=None):
    assert len(tests)==r-1-(known is not None) and min(tests,default=1)>0
    X=(r+1)**2
    p,b=pp
    def upper(x):
        return x**(r-1)*(x*p+b)
    table={0:0,**{x:w-upper(x) for x,w in tests.items()}}
    if known is None:
        known=divided(table)/(2*M*divided({x:X**x for x in table}))
    assert Q(known).denominator==1
    L=int(known)
    pol={x:w-2*M*L*X**x for x,w in table.items()}
    if len(pol)==r:
        assert divided(pol)==0
        pol.pop(next(x for x in pol if x!=0))
    def W(x):
        return interp(pol,x)+upper(x)+2*M*L*Q(X)**x
    moment=Q((-1)**(r+1)*factorial(r)*M,r+2)*(W(-1)+2*L*(2*r+M+4-Q(M,X)))
    return L,W,moment


def run(r,terms,special=False):
    K,={(r-1)*d+e for c,d,e in terms}
    M=K+2*r-2
    full=[]
    for c,d,e in terms:
        F=e
        for _ in range(r-1):
            F=(d,F)
        full.append((c,F))
    L=sum(c*value(F) for c,F in full)
    J=sum(c*mark(F,1,-4) for c,F in full)
    target=Q((-1)**(r+1)*2**(r+1)*factorial(r)*M,r+2)*(Q(2*L,2**(r-1))+J)
    test={x:sum(c*value((2*x,F)) for c,F in full) for x in range(1,2*r+2)}
    pp=coeff(r,terms)
    for step in (1,2):
        for known in (None,L):
            inp={step*x:test[step*x] for x in range(1,r-(known is not None))}
            l,w,m=reconstruct(r,M,pp,inp,known)
            assert l==L and m==target and w(0)==0
            assert all(w(x)==t for x,t in test.items())
            if special and step==1:
                print('L supplied?',known is not None,'x -> W(x-1)',inp,
                      'L recovered',l,'Q(2)',m)
    if special:
        assert L==0 and target==477453312
        assert (test[1],test[2],test[3])==(381841920,1066947840,1948320000)
        print('top two powers',pp,'lowest coefficient',test[1]-sum(pp))
    for f in (ev,power,gap):
        f.cache_clear()
    return len(test)


if __name__=='__main__':
    n=t=0
    for d,e in ((2,4),(2,6),(4,2),(4,6),(4,8),(6,4),(8,4),(6,12)):
        for r in range(2,9):
            n+=1
            t+=run(r,[(1,d,e)])
    for r in range(2,9):
        n+=1
        t+=run(r,[(7,2,2*r+4),(-11,4,6)])
    n+=1
    t+=run(3,[(77,2,6),(-157,4,2)],True)
    print('word inputs:',n,'distinct probe slots per input summed:',t)
    print('reconstructions:',4*n,'W values compared:',4*t)
