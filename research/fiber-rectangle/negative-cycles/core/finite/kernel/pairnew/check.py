"""Exact checks for the affine-parameter theorem. Python 3.10+, standard library.
Use the repository's sixth/lift.py for integer convolutions and the seed."""
from pathlib import Path
from math import factorial
import sys
if not __debug__:
    raise RuntimeError("Enable assertions")
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'sixth'))
from lift import convolution, ordinary


def dual(p,r,K):
    # K[0] = [x]K, J=x/K. Work with sums of steps.
    def solve(t,alpha):
        v=[a%p for a in K[:p]]
        e=[0]*p
        def visit(l,h):
            if l+1==h:
                i=l+1
                if i<p:
                    e[l]=(-2*(i+t)*(i+t+1)*(i+t+alpha)*pow(i,-1,p)*v[l])%p
                return
            m=(l+h)//2
            visit(l,m)
            a=convolution(e[l:m], [x%p for x in K[:h-l-1]],p)
            for i in range(m,h):
                v[i]=(v[i]+a[i-l-1])%p
            visit(m,h)
        visit(0,p)
        assert v[-1]==0
        return [0]+v[:-1]
    v=solve(r,0)
    w=solve(-1-r,1)
    J=[1]
    while len(J)<2*p:
        h=min(2*len(J),2*p)
        t=convolution(J,[x%p for x in K[:h]],p)[:h]
        t=[-x%p for x in t]
        t[0]=(t[0]+2)%p
        J=convolution(t,J,p)[:h]
    vw=convolution(v,w,p)
    d2=-sum(vw[i]*J[2*p+1-i] for i in range(2,len(vw)))%p
    def diag(form):
        return (-2*r*r*(r+1)*sum(v[i]*w[p-i]*pow(i,-1,p)*form(i+r)
                                for i in range(1,p)))%p
    return d2,diag(lambda x:2*x*(x+1)),diag(lambda x:2*x*(3*x+2))


def sample(p,r,k,a,z,s,B,K):
    # Evaluate p^q q! s^(-q) T_{r+ap}(p z) mod p.
    n=r+a*p
    q=a//k
    digit=a-q+1
    assert a<p
    mod=p**digit
    c=[B[j-1]*p**((j+p-1-r)//p)%mod for j in range(1,n+1)]
    e=[0]*n
    def visit(l,h):
        if l+1==h:
            i=l+1
            if i<n:
                d=n-i
                if d%p==0:
                    d//=p
                e[l]=c[l]*i*(i+p*z)*pow(d,-1,mod)%mod
            return
        m=(l+h)//2
        visit(l,m)
        # Multiply contributions by p at every *intermediate* resonance.
        for t in range(a+1):
            lo=max(l,r+t*p-p-1)
            hi=min(m,r+t*p-1)
            if lo>=hi:
                continue
            a1=convolution(e[lo:hi],[x%mod for x in K[:h-lo-1]],mod)
            for j in range(m,h):
                gaps=(j+p-r)//p-t
                assert gaps>=0
                c[j]=(c[j]+2*(j+2)*a1[j-lo-1]*p**gaps)%mod
        visit(m,h)
    visit(0,n)
    assert c[-1]%p**(a-q)==0
    return c[-1]//p**(a-q)*factorial(q)*pow(s,-q,p)*pow(n+1,-1,p)%p


def run(p,r,k,s,expected):
    B,K=ordinary(r+3*p if k==2 else r+8*p,p**(3 if k==2 else 7))
    d2,lam,mu=dual(p,r,K)
    print('p,r,k,s; d2, lambda, mu:',p,r,k,s,d2,lam,mu,flush=True)
    assert (d2*r*r*(r+1)-s)%p==0 if k==2 else d2==0
    def value(q,b,z):
        return sample(p,r,k,k*q+b,z,s,B,K)
    t=value(0,0,0)
    assert t and lam
    assert value(1,0,0)==t
    c=value(0,1,0)
    l=(value(0,1,1)-c)%p
    assert l==lam*t%p
    g=(value(1,1,0)-c)%p
    print("T_r, P1 constant, q, z:",t,c,g,l,flush=True)
    assert (t,c,g,l,mu)==expected
    if k==3:
        out=[[value(q,2,z) for z in range(3)] for q in range(3)]
        assert out==[[(12+q+6*z*z)%13 for z in range(3)] for q in range(3)]
        print("P2 grid:",out)
    else:
        q0=-c*pow(g,-1,p)%p
        if p==11:
            assert q0==3
            assert value(1,1,1)==6
        else:
            assert pow(p,83,167)%167==pow(p,96,193)%193==1 or (pow(p,83,167),pow(p,96,193))==(166,192)
        print("q0, m0, period:",q0,r+p*(2*q0+1),2*p*p)


if __name__=='__main__':
    # Formula (6) at a=0 and a=1 recovers the seed and det C at alpha=0.
    B,K=ordinary(20,11**3)
    seeds=[sample(11,r,2,0,0,1,B,K) for r in range(1,10)]
    dets=[sample(11,r,1,1,0,1,B,K)*pow(2*r*r*(r+1)*seeds[r-1],-1,11)%11
          for r in range(1,10)]
    assert seeds==[6,8,8,9,6,8,2,3,5]
    assert dets==[5,2,8,2,9,0,5,1,3]
    print('11: T_r, det C:',seeds,dets)
    run(11,6,2,5,(8,7,5,5,8))
    run(13,5,3,6,(1,11,0,5,7))
    run(443,2,2,286*12%443,(440,62,42,239,427))
    run(9043,1,2,2*7134%9043,(4522,2375,1536,6319,5002))
