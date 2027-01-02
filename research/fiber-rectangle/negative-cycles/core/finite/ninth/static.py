"""Check static.md using the Python standard library and ../sixth/lift.py."""
from math import isqrt
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"sixth"))
from lift import paths,ordinary


def W_V(n,mod=None):
    w,v=[0,1],[0,1]
    for i in range(2,n+1):
        c=sum(w[j]*(1-2*(i-j))*v[i-j] for j in range(1,i))
        w.append(c % mod if mod else c)
        c=sum(w[i+1-j]*j*w[j] for j in range(1,i+1))
        v.append(c % mod if mod else c)
    return w,v


def mul(f,g):
    return [sum(f[i]*g[k-i] for i in range(k+1)) for k in range(len(f))]


def D(w,g):
    return [sum(w[k+1-i]*i*g[i] for i in range(1,k+1)) for k in range(len(g))]


def exact(n):
    w,v=W_V(n+1)
    vv=mul(v,v)
    cube=mul(w,mul(w,w))
    b=D(w,D(w,v))
    c=[0]
    for k in range(1,n+1):
        c.append(b[k]-2*(k+1)*sum(i*c[i]*cube[k+2-i] for i in range(1,k)))
        assert (w[k+1]-v[k+1]) % k == 0
        assert 10*c[k] == (k+1)*(2*w[k+1]-2*v[k+1]+vv[k+1])
        assert 10*c[k] == (k+1)*((2*k+1)*vv[k+1]-2*k*w[k+1])
    wc=mul(c,w)
    f=[1]+[-i for i in v[1:]]
    wf=mul(w,mul(f,f))
    for k in range(n+1):
        assert 10*wc[k] == 3*v[k]-(k==0)+wf[k+1]
    print("exact static coefficients through",n,"first six",*c[1:7])


def check_p(p):
    cases=[(1,1),(1,2),(2,2)]
    if p<=11:
        cases.extend([(1,3),(p+1,2)])
    max_n=max(k*p**a for k,a in cases)
    guard=int(10%p==0)
    mod=p**(max(a for k,a in cases)+guard)
    w,v=W_V(max_n+1,mod)
    if p==2:
        # ordinary() uses a modular half, so form the input by direct products.
        b=D(w,D(w,v))[1:]
        cube=mul(w,mul(w,w))[3:]
        b=[u%mod for u in b]
        cube=[u%mod for u in cube]
    else:
        b,cube=ordinary(max_n,mod)
    result=[]
    for k,a in cases:
        n=k*p**a
        digits=0
        while p**(digits+1)<=k:
            digits+=1
        m=p**(a-digits)
        s=paths(n,m,[i%m for i in b],[i%m for i in cube])
        vv=sum(v[i]*v[n+1-i] for i in range(1,n+1))
        assert (10*s-vv)%m == 0
        numerator=(n+1)*((2*n+1)*vv-2*n*w[n+1])
        assert (10*s-numerator)%(m*p**guard) == 0
        result.append(s)
    print(p,*result)
    return len(cases)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    exact(80)
    print("p then S_n for n=p,p^2,2p^2 and (p<=11) p^3,(p+1)p^2 mod p^(a-b)")
    count=0
    for p in range(2,32):
        if all(p%i for i in range(2,isqrt(p)+1)):
            count+=check_p(p)
    print("moving-path and static comparisons",count)
