"""Exact comparisons for starcuts.tex.
Run Python 3.10+ without -O. No third-party libraries.
"""
from math import comb, factorial
from fractions import Fraction as F
from collections import defaultdict
from itertools import combinations, permutations

if not __debug__:
    raise RuntimeError("Run with assertions")


def partition(n,bound=None):
    if n==0:
        yield ()
        return
    if bound is None:
        bound=n
    for a in range(min(n,bound),0,-1):
        for t in partition(n-a,a):
            yield (a,)+t


def stars(v):
    off=0
    result=set()
    for a in v:
        result.update((off,k) for k in range(off+1,off+a+1))
        off+=a+1
    return result


def table(v,cap):
    # q nontrivial stars, r double selections.
    w={(0,0):1}
    for a in v:
        z=defaultdict(int)
        for (q,r),x in w.items():
            z[q,r]+=x
            if 2*q+r+2<=cap:
                z[q+1,r]+=a*x
            if a>=2 and 2*q+r+3<=cap:
                z[q+1,r+1]+=comb(a,2)*x
        w=z
    return w


def vec(n,v,cap):
    assert sum(v)+len(v)<=n
    z=table(v,cap)
    out=[]
    for k in range(3,cap+1):
        b=0
        for (q,r),x in z.items():
            if q and 2*q+r<=k:
                b+=((-1)**(q+r+1)*2**(2*q+r-2)*x
                    *comb(n-2*q-r,k-2*q-r)*factorial(k-q-r-1))
        assert 0<=b<=comb(n,k)*factorial(k-1)//2
        out.append(b)
    return tuple(out)


def cycle_mask(n,k,E):
    for U in combinations(range(n),k):
        for tail in permutations(U[1:]):
            if tail[0]<tail[-1]:
                a=(U[0],)+tail+(U[0],)
                yield sum(1<<E.index(tuple(sorted(e))) for e in zip(a,a[1:]))


def enumerate_small(n):
    E=list(combinations(range(n),2))
    count=patterns=0
    masks=[list(cycle_mask(n,k,E)) for k in range(3,n+1)]
    for m in range(n):
        for v in partition(m):
            if sum(v)+len(v)>n:
                continue
            word=sum(1<<E.index(e) for e in stars(v))
            direct=tuple(sum((u&word).bit_count()&1 for u in group) for group in masks)
            assert direct==vec(n,v,n)
            count+=len(direct)
            patterns+=1
    print("cycle counts",n,"patterns",patterns,"entries",count)


def formula34(n,m,a,p=0,c=0,t=0):
    b3=m*(n-2)-2*a+4*t
    b4=m*((n-2)*(n-3)-2*(m-1))-2*(n-5)*a+4*p-8*c
    return b3,b4


def exhaustive34(n):
    E=list(combinations(range(n),2))
    t=list(cycle_mask(n,3,E))
    q=list(cycle_mask(n,4,E))
    pairs=[(1<<i)|(1<<j) for i,j in combinations(range(len(E)),2)
           if set(E[i])&set(E[j])]
    paths={c^(1<<i) for c in q for i in range(len(E)) if c>>i&1}
    for x in range(1<<len(E)):
        def inside(family):
            return sum(g&x==g for g in family)
        b3,b4=formula34(n,x.bit_count(),inside(pairs),inside(paths),inside(q),inside(t))
        assert b3==sum((word&x).bit_count()&1 for word in t)
        assert b4==sum((word&x).bit_count()&1 for word in q)
    print("short formulas",n,"signings",1<<len(E))



def sharp():
    # A half star and a clique versus disjoint paths. Short formulas are exact.
    for j in range(6,4000,8):
        m=j*(j-1)//2
        t=comb(j,3)
        u=(3*j-2)//8
        n=32*t+8*m+4-4*u
        a=n//2
        l=3*t//2-u*m+comb(u,2)
        assert 2*l==3*t-2*u*m+u*(u-1)
        assert n%4==0 and a+1+j<=n and 0<8*l<3*t
        h=n//4+m
        blocks=(l,t-2*l,h-2*t+l)
        assert min(blocks)>=0 and sum(x*y for x,y in zip(blocks,(4,3,2)))<=n
        x=formula34(n,a+m,comb(a,2)+3*t,12*comb(j,4),3*comb(j,4),t)
        y=formula34(n,h,t,l)
        assert x==y
        if j in (6,14,22,30):
            print("sharp",j,n,"paths of sizes 4 3 2",*blocks,"counts",*x)
    print("sharp family",len(range(6,4000,8)))
    for z in range(2,501):
        n=32*z+6
        a=16*z+2
        assert formula34(n,a,comb(a,2))[1]==formula34(n,8*z+2,6*z+1,3*z)[1]
    print("even orders, rectangles alone",499)


def matched():
    for r in range(1,501):
        n=8*r+4
        A=formula34(n,5*r+2,comb(4*r+2,2))
        B=formula34(n,3*r+1,0)
        assert A==B
        if r>=5:
            n=16*r+3
            A=formula34(n,8*r+1,comb(8*r+1,2))
            B=formula34(n,4*r+1,r,r)
            assert A[1]==B[1]
    print("equal b3 and b4",500,"equal b4 alone",496)
    for r in (1,2,3,8,16):
        n=8*r+4
        v=(4*r+2,)+(1,)*r
        w=(1,)*(3*r+1)
        l,rhs=vec(n,v,n),vec(n,w,n)
        assert l[:2]==rhs[:2]
        f,g=F(2*l[-1],factorial(n-1)),F(2*rhs[-1],factorial(n-1))
        print("same b3,b4",n,*l[:2],"hamilton",format_fraction(f),format_fraction(g))


def format_fraction(x):
    y=x*10**9
    v=int(y+F(1,2))
    return "%d.%09d"%(v//10**9,v%10**9)


def pr(d,a=1):
    return tuple(tuple(a*j for j in range(1,d+1) if j%2==p for _ in range(comb(d,j)))
                 for p in (0,1))


def check_gap(v,w,d,n):
    q,r=(d+1)//2,d//2
    k=q+d
    dp=sum(x**d for x in v)-sum(x**d for x in w)
    assert dp!=0
    lhs,rhs=vec(n,v,k),vec(n,w,k)
    assert lhs[:-1]==rhs[:-1]
    coeff=F((-1)**(d+q)*2**(d+q-2-r)*factorial(q-1)**2,
            factorial(q-r)*factorial(r))
    assert lhs[-1]-rhs[-1]==dp*coeff
    return lhs[-1]-rhs[-1]


# Counts (vertices, negative edges, wedges, triangles, paths minus 2 squares).
def add(X,Y,b=1):
    return tuple(x+b*y for x,y in zip(X,Y))


def clique(j):
    return (j,comb(j,2),3*comb(j,3),comb(j,3),6*comb(j,4))


def bip(i,j):
    return (i+j,i*j,i*comb(j,2)+j*comb(i,2),0,2*comb(i,2)*comb(j,2))


def largest(rem,lo,hi,w):
    assert w(lo)<=rem<w(hi)
    while hi-lo>1:
        mid=(lo+hi)//2
        if w(mid)<=rem:
            lo=mid
        else:
            hi=mid
    return lo


def envelope(n,h,*,old=False):
    # A simple sufficient rounding choice, with even edge-count difference.
    from math import isqrt
    zero=(0,0,0,0,0)
    x=n//2
    a0=bip(h,x)
    b0=add(zero,bip(h,h),n//(4*h))
    L=2*((a0[2]-b0[2])//(n-2))-(0 if old else 4)
    assert L>0
    wedge_surplus=a0[2]-b0[2]-L*(n-2)//2
    if old:
        assert 0<=wedge_surplus<n-2
    else:
        assert 2*(n-2)<=wedge_surplus<3*(n-2)
    m=(1 if old else 2)*isqrt(isqrt(n**3))
    a_edges=a0[1]+m
    b_edges=a_edges-L
    budget=L*(n-1-a_edges-b_edges)//2+a0[4]-b0[4]
    assert budget>0
    def value(j):
        _,_,_,T,U=clique(j)
        return (n-5)*T-U
    A=a0
    it=0
    while budget>=n-5:
        j=largest(budget,3,isqrt(n),value)
        A=add(A,clique(j))
        budget-=value(j)
        it+=1
    if old and A[1]>a_edges:
        return 'clique budget'
    assert 0<=budget<n-5 and A[1]<=a_edges
    A=add(A,bip(1,1),a_edges-A[1])
    remain=budget
    B=b0
    while remain>=2:
        j=largest(remain,2,isqrt(n),lambda j:bip(j,j)[4])
        B=add(B,bip(j,j))
        remain-=bip(j,j)[4]
    if remain:
        B=add(B,(4,3,2,0,1))
    assert B[4]-b0[4]==budget
    target=wedge_surplus+A[3]
    remain=target-(B[2]-b0[2])
    if old and remain<0:
        return 'adjacent budget'
    assert remain>=0
    while remain:
        j=largest(remain,2,n,lambda j:comb(j,2))
        B=add(B,bip(1,j))
        remain-=comb(j,2)
    assert B[1]<=b_edges
    B=add(B,bip(1,1),b_edges-B[1])
    assert A[0]<=n and B[0]<=n and A[1]-B[1]==L
    def counts(C):
        _,m,a,t,u=C
        return formula34(n,m,a,p=u,t=t)
    assert counts(A)==counts(B)
    return it, A[0],B[0],budget


def general():
    # Huge integer orders are handled only through component counts.
    count=0
    obsolete={'clique budget':0,'adjacent budget':0}
    for h in range(1,11):
        for e in (20,24,32,40,64,96):
            for delta in range(0,4*h+2):
                n=2**e+delta
                old=envelope(n,h,old=True)
                if isinstance(old,str):
                    obsolete[old]+=1
                result=envelope(n,h)
                count+=1
                if h in (1,2,10) and e==20 and delta==0:
                    print("construction",n,"centers",h,"cliques,used-vertices,residual",*result)
    assert obsolete=={"clique budget":42,"adjacent budget":1}
    print("original schedule failures",obsolete)
    print("general envelope",count)


def initial():
    tests=0
    for n in range(4,23):
        pool=defaultdict(list)
        for m in range(n):
            for v in partition(m):
                if sum(v)+len(v)>n:
                    continue
                pool[m].append(v)
        for m,part in pool.items():
            for v,w in combinations(part,2):
                for d in range(2,20):
                    if sum(x**d for x in v)!=sum(x**d for x in w):
                        check_gap(v,w,d,n)
                        tests+=1
                        break
                else:
                    raise RuntimeError("unseparated partitions")
    print("partition pairs",tests)
    for d in range(3,11):
        for a in (1,2,5):
            v,w=pr(d,a)
            n=2**(d-1)*d*a+1
            assert niv(v,d)==niv(w,d)
            gap=check_gap(v,w,d,n)
            assert sum(x**d for x in v)-sum(x**d for x in w)==(-1)**d*a**d*factorial(d)
            if a==1:
                print("order",d,"first length",(3*d+1)//2,"gap",gap)
    for a in range(1,21):
        v,w=(3*a,3*a),(4*a,a,a)
        assert check_gap(v,w,3,8*a+1)==48*a**3
    print("two against three stars",20)


def niv(v,d):
    return tuple(sum(i**k for i in v) for k in range(1,d))


if __name__=="__main__":
    for n in range(3,10):
        enumerate_small(n)
    for n in range(4,7):
        exhaustive34(n)
    matched()
    sharp()
    general()
    initial()
