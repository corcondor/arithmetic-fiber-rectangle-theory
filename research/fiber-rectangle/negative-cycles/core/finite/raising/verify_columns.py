"""Direct cumulative-polynomial check, without using cuts or the derivative symbol."""
from functools import cache
from collections import Counter
from math import comb,factorial
from fractions import Fraction as Q
from small import depth, pair, labels, rows, L, det
if not __debug__:raise RuntimeError('Enable assertions.')
@cache
def P(F,t):
    # sparse associative expansion in cumulative variables, y_0=0
    def merge(a,b,w=1):
        for u,x in a.items():
            for v,y in b.items():
                m=tuple(i+j for i,j in zip(u,v))
                h[m]+=w*x*y
    h=Counter()
    if type(F)==int:
        for i in range(F+1):
            if i and not t[0]:continue
            z=[0]*4
            z[t[0]-1]=i
            z[t[1]-1]+=F-i
            h[tuple(z)]+=(-1)**i*comb(F,i)
    else:
        for (A,B),sign in ((F,1),(F[::-1],-1)):
            m,n=depth(A),depth(B)
            merge(P(B,t[:n+1]),P(A,t[n:]),sign)
            for i in range(n):
                q=P(B,t[:i+1]+t[i+m+1:])
                merge(P(A,t[i:i+m+1]),q,sign)
                merge(P(A,t[i+1:i+m+2]),q,-sign)
    return {k:v for k,v in h.items() if v}

def direct(F,D,J):
    r=depth(F)
    p=P(F,tuple(range(r+1)))
    for j in J:
        t=(D-(r-1)*j,)+(j,)*(r-1)+(0,)*(4-r)
        assert p.get(t,0)==pair(F,D,j)
    # work in the original A_i
    def mul(x,y):
        return tuple(sum(x[j]*y[i-j]for j in range(i+1))for i in range(r))
    @cache
    def powe(k,b):
        if not b:return (1,)+(0,)*(r-1)
        if b==1:
            v=[k]
            for i in range(1,r):
                v.append(sum(v[a]*v[i-1-a]for a in range(i))-(r+1)*v[i-1])
            return tuple(v)
        return mul(powe(k,1),powe(k,b-1))
    z=[0]*r
    for u,c in p.items():
        v=(c,)+(0,)*(r-1)
        for k,b in enumerate(u,1):
            v=mul(v,powe(k,b))
        z=[x+y for x,y in zip(z,v)]
    assert not any(z[:-1]) and z[-1]==L(F)

def verify(r,d,H,jj):
    w=3*r+d
    h=w+r
    a=h//2
    c=Q((-1)**a*2*h,factorial(a-1))
    k=-c*Q(2*factorial(r),r+1)*(h-2)
    M=[[pair(f,w-r,j)for j in jj]for f in H]
    V=[L(f) for f in H]
    x=[k*Q(det([u[:j]+[v]+u[j+1:]for u,v in zip(M,V)]),det(M))for j in range(len(M))]
    assert all(sum(u*v for u,v in zip(row,x))==k*l for row,l in zip(M,V))
    print('depth, weight, cut matrix, spin, factor, coordinates',r,w,M,V,k,*(str(v)for v in x))
    for f in H:direct(f,w-r,jj)
    return x
if __name__=='__main__':
    verify(2,8,[(2,10),(4,8)],[2,4])
    assert verify(3,2,[(2,(2,4))],[2])==[Q(-12096,25)]
    assert verify(3,4,[(2,(2,6)),(4,(2,4))],[2,4])==[Q(40192,35),Q(-1481728,875)]
    assert verify(4,2,[(2,(2,(2,4)))],[2])==[Q(-27648,7)]
    for r,m in ((3,14),(4,8)):
        cnt=0
        for d in range(2,m+1,2):
            for f in rows(r,d):
                direct(f,d+2*r,labels(r,d))
                cnt+=1
            P.cache_clear()
        print('Extra comparisons by coefficient extraction at depth',r,cnt)
