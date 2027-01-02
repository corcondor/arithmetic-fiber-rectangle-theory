"""Two computations on a quadratic grid for repeated Ihara brackets.
Python 3.10+, run with assertions. L_m normalization as in fourth.tex.
"""
from functools import cache
from math import comb

def algebra(n):
    x=[0,1]+[0]*(n-1)
    def lin(*pairs):
        return [sum(k*f[i] for k,f in pairs) for i in range(n+1)]
    def mul(f,g):
        return [sum(f[i]*g[j-i] for i in range(j+1)) for j in range(n+1)]
    def deriv(f):
        return [j*f[j] for j in range(1,n+1)]+[0]
    return x,lin,mul,deriv

def grid(a,b,m,points=None):
    x,lin,mul,_=algebra(m)
    Y=[[comb(2*j,j)//(j+1)*i**(j+1) for j in range(m+1)]
       for i in range(m+1)]
    if points is not None:
        Y=[[i]+[0]*m for i in points]
    def dep(t): return 1 if type(t)==int else dep(t[0])+dep(t[1])
    @cache
    def ev(t,p):
        if type(t)==int:
            gap=lin((1,Y[p[1]]),(-1,Y[p[0]]))
            r=[1]+[0]*m
            for _ in range(t-1): r=mul(r,gap)
            return r
        f,g=t
        r,s=dep(f),dep(g)
        def ins(u,v,h,k):
            terms=[]
            for j in range(k):
                z=lin((1,ev(u,p[j:j+h+1])),(-1,ev(u,p[j+1:j+h+2])))
                terms.append((1,mul(z,ev(v,p[:j+1]+p[j+h+1:]))))
            return lin(*terms)
        return lin((1,ins(f,g,r,s)),(-1,ins(g,f,s,r)),
                   (1,mul(ev(g,p[:s+1]),ev(f,p[s:]))),
                   (-1,mul(ev(f,p[:r+1]),ev(g,p[r:]))))
    tree=b
    for _ in range(m-1): tree=(a,tree)
    z=ev(tree,tuple(range(m+1)))
    if points is not None: return z[0]
    assert not any(z[:m-1])
    return z[m-1]

def recurrence(a,b,n):
    d,e=a-1,b-1
    g=[0,1]
    for m in range(2,n+1):
        g.append(sum(2*comb(m-2,i-1)*i**d*(2*(m-i)-(d+2)*i)*g[i]*g[m-i]
                     for i in range(1,m)))
        assert (-1)**(m-1)*g[m]>0
    h=[k**e*g[k] for k in range(1,n+1)]
    out=[h[0]]
    for r in range(1,n):
        u=h[1:]
        for p in range(len(u)):
            M=r+p+1
            for j in range(p+1):
                i,l=r+j,p-j+1
                K=2*((d+2)*i*M**d-2*i*l**d+(e-d-2)*l*(M**d-l**d))
                u[p]+=comb(p,j)*K*h[j]*g[l]
        h=u
        out.append(h[0])
    return out

def operator(a,b,n):
    d,e=a-1,b-1
    C,E=(d+2)//2,(e-d-2)//2
    x,lin,mul,deriv=algebra(n)
    def V(f,k):
        for _ in range(k): f=mul(W,deriv(f))
        return f
    W=x
    for _ in range(n):
        W=lin((1,x),(1,mul(W,V(W,d-1))),(-C,mul(x,V(W,d))))
    vd=V(W,d)
    assert W==lin((1,x),(1,mul(W,V(W,d-1))),(-C,mul(x,vd)))
    def P(f):
        D=mul(x,deriv(f))
        g=lin((C,D),(E,f))
        return lin((1,D),(1,V(mul(W,g),d)),(-1,mul(vd,g)))
    A=V(x,e)
    out=[]
    for r in range(1,n+1):
        assert not any(A[:r])
        out.append(A[r]*4**(r-1))
        A=lin((1,P(A)),(-r,A))
    return out

if __name__=='__main__':
    if not __debug__: raise RuntimeError("Enable assertions.")
    pairs=0
    for a in (3,5,7,9,11,15):
        for b in (3,5,7,9,11,13,17):
            pairs+=1
            h=recurrence(a,b,16)
            assert h==operator(a,b,16)
            assert h[:6]==[grid(a,b,m) for m in range(1,7)]
            d,e=a-1,b-1
            assert h[1]==2*(e*(2**d-1)-d*(2**e-1))
            if a==b: assert not any(h[1:])
            if a%4==3 and b%4==1:
                for m in (1,2,4,8,16):
                    z=h[m-1]
                    assert (z&-z)==2**(3*(m-1))//m
            if (a,b) in ((3,5),(3,7),(5,3),(7,5),(3,9),(5,7),(7,9)):
                print((a,b),h[:4])
    print(pairs,'pairs. Grid = recurrence through depth 6.')
    print('Recurrence = operator through depth 16. Checks passed.')

    points=(0,1,2,4)
    f,g=grid(3,7,3,points),grid(5,3,3,points)
    assert (f,g)==(40320,18000)
    assert 77*grid(3,7,3)==157*grid(5,3,3)
    assert 77*f-157*g==278640
    print('Depth 3, weight 13. Off-grid evaluation of kernel vector:',77*f-157*g)
