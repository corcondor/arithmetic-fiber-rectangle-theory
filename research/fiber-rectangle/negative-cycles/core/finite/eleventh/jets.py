"""Universal differential polynomials and independent cyclic checks. Python 3.10+."""
from collections import defaultdict
from functools import cache
from fractions import Fraction as F
from math import comb, factorial as fac, prod
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'fourth'))
from intervals import lie


# Sorted tuples represent products of derivatives of Q.
def add(out,c,a,b,more=()):
    for i,x in a.items():
        for j,y in b.items():
            out[tuple(sorted(i+j+more))]+=c*x*y


def diff(a):
    out=defaultdict(int)
    for t,c in a.items():
        for j,i in enumerate(t):
            out[tuple(sorted(t[:j]+(i+1,)+t[j+1:]))]+=c
    return out


@cache
def G(m):
    if m==1:
        return {():1}
    out=defaultdict(int)
    for i in range(1,m):
        l=m-i
        a,b=G(i),G(l)
        c=comb(m-2,i-1)*i*i
        add(out,c*i,a,diff(b))
        add(out,-c*l,diff(a),b)
        add(out,-2*c*i,a,b,(0,))
    return {k:v for k,v in out.items() if v}


@cache
def H(n,m):
    if n==1:
        return {t:m**4*c for t,c in G(m).items()}
    out=defaultdict(int,H(n-1,m))
    for i in range(n-1,m):
        l=m-i
        a,b=H(n-1,i),G(l)
        c=comb(m-n,i-n+1)
        add(out,c*(l*l-m*m)*i,a,diff(b))
        add(out,c*(m*m-l*l)*l,diff(a),b)
        add(out,2*c*(m**3-l**3),a,b,(0,))
    return {k:v for k,v in out.items() if v}


def evaluate(p,q):
    return sum(c*prod(q[j] for j in t) for t,c in p.items())


def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))


def mul(a,b):
    return tuple(sum(a[j]*b[i-j] for j in range(i+1)) for i in range(len(a)))


def div(a,b):
    q=[]
    for i,x in enumerate(a):
        q.append(F(x-sum(q[j]*b[i-j] for j in range(i)),b[0]))
    return tuple(q)


def power(a,n):
    w=(1,)+(0,)*(len(a)-1)
    for _ in range(n):
        w=mul(w,a)
    return w


def cyclic(v):
    @cache
    def square(i,j):
        a=sub(v[i],v[j])
        return mul(a,a)

    @cache
    def delete(I):
        if len(I)==2:
            a=square(*I)
            return mul(a,a)
        s=[0]*len(v[0])
        for j,i in enumerate(I):
            a=sub(square(I[j-1],i),square(i,I[(j+1)%len(I)]))
            for k,x in enumerate(mul(a,delete(I[:j]+I[j+1:]))):
                s[k]+=x
        return tuple(s)
    return delete(tuple(range(len(v))))


def d(v):
    return div(sub(sub(v[2],v[1]),sub(v[1],v[0])),sub(v[2],v[0]))


def invariant(v):
    a,b=sub(v[1],v[0]),sub(v[2],v[1])
    t=tuple(i+j+k for i,j,k in zip(mul(a,a),mul(b,b),mul(a,b)))
    return div(tuple(256*x for x in power(t,3)),power(mul(mul(a,b),sub(v[2],v[0])),2))


def depth_three():
    def actual(i):
        a=[i]
        for n in range(4):
            a.append(sum(a[k]*a[n-k] for k in range(n+1))-4*a[-1])
        return tuple(a)
    v=[actual(i) for i in range(4)]
    B=sub(v[2],v[1])
    l,r=invariant(v[:3]),invariant(v[1:])
    avg=tuple((x+y-3456*(k==0))/6 for k,(x,y) in enumerate(zip(l,r)))
    c=cyclic(v)
    scale=mul(power(B,8),avg)
    assert c[:4]==(0,0,1728,-20736)
    assert (avg[3]-l[3]/3,scale[3]-avg[3],c[3]-l[3]/3)==(6912,-13824,-6912)
    for name,a in [('F3',c),('JL',l),('JR',r),('B',B),('corrected',scale),('residual',sub(c,scale))]:
        print(name,*a)
    assert sub(c,scale)==(0,0,0,0,20096)


def cat(n):
    return comb(2*n,n)//(n+1)


def check_profile(f,r):
    # Recover all normalized Taylor coefficients solely from two marked triples.
    v=[tuple(f[j]*F(i,2)**j for j in range(1,r+1)) for i in (-3,-1,1,3)]
    l,u=d(v[:3]),d(v[1:])
    e=[(x+(-1)**(k+1)*y)/2 for k,(x,y) in enumerate(zip(u,l))]
    assert e==list(u)
    a=[0,1]
    for m in range(1,r):
        def B(j):
            return F(3**j-(-1)**j,2**j)
        j=m+1
        A=F(3**j-2+(-1)**j,2**j)
        a.append((2*e[m]+sum(B(j)*a[j]*e[m+1-j] for j in range(2,m+1)))/A)
    assert a==f
    q=[fac(k)*c for k,c in enumerate(div(tuple(i*(i-1)*a[i] for i in range(2,r+1)),
                                            tuple(i*a[i] for i in range(1,r))))]
    v=[tuple(f[j]*i**j for j in range(1,r+1)) for i in range(r+1)]
    L=evaluate(H(r,r),q)
    assert cyclic(v)==(0,)*(r-1)+(L,)
    if r==4:
        assert L==144000*e[1]**3
    if r==5:
        a,b,c=e[1:4]
        assert 5*L==165888*(826*a**4+254*a*a*b-132*a*c+165*b*b)
    return L


def pullback(r,pair=False):
    # d_i(d) via inverse substitution, truncated modulo d^r.
    one=(1,)+(0,)*(r-1)
    x=(0,1)+(0,)*(r-2)
    def T(d):
        y=mul(d,d)
        return div(mul(d,sub(one,y)),power(tuple(a+b for a,b in zip(one,y)),2))
    def shift(base,i):
        t=T(base)
        target=div(t,sub(one,tuple(4*i*z for z in t)))
        s=base
        for _ in range(r-1):
            s=sub(s,sub(T(s),target))
        assert T(s)==target and all(z.denominator==1 for z in s)
        return tuple(map(int,s))
    if pair:
        # Moving triples 012 and 123 on the depth-three grid in its original x.
        def actual(i):
            a=[i]
            for n in range(r-1):
                a.append(sum(a[k]*a[n-k] for k in range(n+1))-4*a[-1])
            return tuple(a)
        y=[actual(i) for i in range(4)]
        s,t=d(y[:3]),d(y[1:])
        ds=[s,t]
        for i in range(3,r):
            left,right=shift(s,i-1),shift(t,i-2)
            assert left==right
            ds.append(tuple((a+b)//2 for a,b in zip(left,right)))
        ds=[tuple(map(int,v)) for v in ds]
    else:
        ds=[shift(x,i) for i in range(1,r)]
    v=[(0,)*r]
    for j in range(1,r+1):
        g=one
        for i,a in enumerate(ds,1):
            g=mul(g,tuple(b+(1 if i<j else -1)*c for b,c in zip(one,a)))
        v.append(tuple(x+y for x,y in zip(v[-1],g)))
    return cyclic(v)


def main():
    depth_three()
    print('P2..P5, tuple entries are derivative orders')
    for r in range(2,6):
        print(r,sorted(H(r,r).items()))
    print('depth, terms, leading coefficient on the quadratic inverse')
    for r,L,_ in lie(18):
        p=H(r,r)
        assert all(sum(t)+len(t)==r-1 for t in p)
        assert evaluate(p,[2*4**j*fac(j) for j in range(r)])==L
        if r>=4:
            assert (r-2,) not in p
        if r>=5:
            assert r*p[0,r-3]==-6*(3*r-4)*fac(r+1)*fac(r-1)
        if 2<=r<=10:
            assert check_profile([0]+[cat(j) for j in range(r)],r)==L
            check_profile([0,1]+[(-1)**j*(3*j+1) for j in range(2,r+1)],r)
            assert pullback(r)==(0,)*(r-1)+(L,)
            if r>=3:
                assert pullback(r,True)==(0,)*(r-1)+(L,)
        print(r,len(p),L)
    print('Direct cyclic deletion for two profiles, one-curve r=2..10 and two-curve r=3..10 pullbacks OK')


if __name__=='__main__':
    main()
