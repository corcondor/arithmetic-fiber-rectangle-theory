"""Formal motivic primitive projection at depth three, weight eleven."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import product
from math import factorial,comb
from functools import lru_cache

def inc(d,i): return tuple(t+(j==i) for j,t in enumerate(d))
def add(d,e): return tuple(j+k for j,k in zip(d,e))

def H(k,r,uorder):
    # sum rising/falling factorial products at u^uorder
    d=defaultdict(int)
    for ij in product(range(k*k),repeat=r):
        I,J=zip(*(divmod(x,k) for x in ij)) if r else ((),())
        v=tuple(sum(j<=l<i for i,j in zip(I,J)) for l in range(k-1))
        poly={(0,0):1}
        for s,L in ((1,I),(-1,J)):
            for i,n in Counter(L).items():
                c=2*i+1-k
                for j in range(n):
                    terms={(0,0):s*j,(0,1):1,(1,2):c,(2,3):(3*c*c+1-k*k)//2}
                    q=defaultdict(int)
                    for (u,p),a in poly.items():
                        for (w,h),b in terms.items():
                            if u+w<=uorder and b: q[u+w,p+h]+=a*b
                    poly=q
        for (u,p),a in poly.items():
            d[u,p,v]+=a
    return d

def kernel(k):
    n=k-1
    # gamma ratio, denominator, signs, H
    zero=(0,)*n
    Q=defaultdict(F)
    for r in range(n+1):
        ratio=[F((-1)**r,factorial(r))]+[F(0)]*(n-r)
        for i in range(1,r+1):
            for j in range(1,len(ratio)): ratio[j]-=i*ratio[j-1]
        for (w,p,v),a in H(k,r,n-r).items():
            for j in range(n-r-w+1):
                Q[r+w+j,p,zero,v]+=ratio[j]*a
                if r+w+j+2<=n: Q[r+w+j+2,p+2,zero,v]-=k*k*ratio[j]*a
    # exponential corrections (alpha-l*z)*a_l
    for i in range(n):
        l=i+1
        b,c=l*(k-l),k-2*l
        for m,r in enumerate((-b,b*c,b*b-b*c*c),1):
            R=Q.copy()
            for (u,p,w,v),a in Q.items():
                for j in range(1,(n-u)//m+1):
                    w=inc(w,i)
                    R[u+m*j,p+(m+1)*j,w,v]+=a*r**j/factorial(j)
            Q=R
    Q={(p,w,v):a for (u,p,w,v),a in Q.items() if u==n and a}
    # adjoint Prod_i (z+partial_i-partial_{i-1})
    for i in range(k):
        R=defaultdict(F)
        for (p,w,v),a in Q.items():
            R[p+1,w,v]+=a
            for j,s in ((i,1),(i-1,-1)):
                if 0<=j<n:
                    R[p,w,v]-=s*a*v[j]
                    if w[j]:
                        ww=tuple(h-int(r==j) for r,h in enumerate(w))
                        R[p,ww,v]+=s*a*w[j]
        Q=R
    G=defaultdict(F)
    for (p,w,v),a in Q.items(): G[p,w]+=a
    return {k:a for k,a in sorted(G.items()) if a}

def word(s):
    return ''.join('1'+'0'*(r-1) for r in reversed(s))

@lru_cache(None)
def cuts(w,rs):
    if not rs: return int(not w)
    r=rs[0]
    p='0'+w+'1'
    c=0
    for j in range(len(w)-r+1):
        b=w[j:j+r]
        if b.count('1')!=1 or p[j]==p[j+r+1]:continue
        a=b.index('1')
        c+=(-1)**(a+1+int(p[j]))*comb(r-1,a)*cuts(w[:j]+w[j+r:],rs[1:])
    return c

def bracket(s,a=3,b=5):
    w=word(s)
    if len(s)==2: return cuts(w,(a,b))-cuts(w,(b,a))
    return -(cuts(w,(a,a,b))-2*cuts(w,(a,b,a))+cuts(w,(b,a,a)))

def compositions(w,n):
    if n==1:
        if w>0:yield (w,)
        return
    for i in range(1,w-n+2):
        for t in compositions(w-i,n-1):
            yield (i,)+t

def project(G,n=3,a=3,b=5):
    k=n+1
    W=a*(n-1)+b
    ans=defaultdict(F)
    sums=defaultdict(F)
    for s in compositions(W,n):
        v=bracket(s,a,b)
        for (d,p),c in G.items():
            h=d+W-n-sum(p)-1
            if any(i<=j for i,j in zip(s,p)):continue
            cf=F((-1)**n*factorial(k),k*k)*c
            l=r=cf
            for j,(w,m) in enumerate(zip(s,p)):
                l*=comb(w-1,m)*factorial(m)*(-(n-j))**(w-m-1)
                r*=comb(w-1,m)*factorial(m)*(j+1)**(w-m-1)
            ans[h]+=l*v+(-1)**n*r*bracket(s[::-1],a,b)
            sums[h,s]+=l
            sums[h,s[::-1]]+=(-1)**n*r
    return dict(sorted(ans.items())),{k:v for k,v in sorted(sums.items()) if v}

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Run without -O')
    for k in (3,4):
        G=kernel(k)
        print('k',k)
        print("chamber polynomial (z exponent, gap powers) followed by coefficient")
        for key,val in G.items():print(key,val)
        print('base:',bracket((5,3) if k==3 else (5,3,3)))
        D,Sums=project(G,k-1)
        print('proj',D)
        assert D[10 if k==3 else 14]==(384 if k==3 else -62208)
        if k==3: print(Sums)
        else:
            for s in compositions(11,3):
                print(s,bracket(s),Sums.get((14,s),0))
