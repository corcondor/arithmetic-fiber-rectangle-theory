"""Tests for the distribution and the two-to-one correspondence in triangle.tex.
All finite checks use exact integers. No third-party modules or data required.
"""
from itertools import combinations
from math import comb, factorial, perm
from random import Random
from functools import lru_cache
from collections import Counter
import sys
from parity_check import graph, reduced, ncv
from triangle_check import base, degrees

if not __debug__:
    raise SystemExit("Enable assertions")


def steps(n):
    return [int(n%2==0),2,3,3+n%2]+[j-2-int((n-j)%2==0) for j in range(7,12)]


def residues(n,b):
    # b may itself be a residue vector, with zero entries at j=0,1,2.
    u=b[3]&1
    assert n%2 or u==0
    m=((b[3]-(n-2)*u)//2)&1 if n%2 else 0
    assert (b[4]-(n-3)*b[3])%4==0
    assert (b[5]-(n-4)*b[4]+4*(n-4)*m)%8==0
    assert (b[6]-(n-5)*b[5]+4*(n-5)*(n-4)*m)%(8<<int(n%2))==0
    for j in range(7,n+1):
        a=n-j+1
        D=b[j]-2*a*b[j-1]+a*(a+1)*b[j-2]
        step=steps(n)[j-3] if j<=11 else 9
        assert D%(1<<step)==0,(n,j,D,step)
        if j>=12:
            # For j>=12 the three original coefficients need not be zero.
            # It is the SECOND difference that is always zero mod 512.
            assert D%512==0


def matrix_poly(M):
    # Newton identities, low to high index in det(I-t M).
    n=len(M)
    P=[[int(i==j) for j in range(n)] for i in range(n)]
    s,c=[0],[1]
    for k in range(1,n+1):
        P=[[sum(x*y for x,y in zip(u,v)) for v in M] for u in P]
        s.append(sum(P[i][i] for i in range(n)))
        z=-sum(s[i]*c[k-i] for i in range(1,k+1))
        assert z%k==0
        c.append(z//k)
    return c


def coeff(c,n,k):
    return sum((-1)**(k-i)*comb(n-i,k-i)*x for i,x in enumerate(c[:k+1]))


def eval_pair(a):
    n=len(a)
    b=ncv(a)
    residues(n,b)
    h=4+(n&1)
    H=1<<h
    b=[v%H for v in b]
    c=matrix_poly([[0 if i==j else 1-2*(a[i]>>j&1) for j in range(n)] for i in range(n)])
    p=[v%(4*H) for v in c]
    T=sum(v*v for v in degrees(a))
    F=(T//(H//4))%2
    # Recover the polynomial and T from b modulo H alone.
    R=[0,0,0]+[perm(n,j)//(2*j)-2*b[j] for j in range(3,6)]
    low=[1,0,-comb(n,2),-2*R[3],3*comb(n,4)-2*R[4],2*comb(n-3,2)*R[3]-2*R[5]]
    q=[coeff(low,n,j)%(4*H) for j in range(6)]+[0]*(n-5)
    if n%2:
        u=b[3]%2
        mu2=((b[3]-(n-2)*u)//2)%2
        mu3=((b[4]-(n-3)*b[3])//4+(1+u)*mu2)%2
        W=(b[7]-2*(n-6)*b[6]+(n-6)*(n-5)*b[5])//16
        q[6]=64*((W+(1+u)*mu3)%2)
        q[7]=64*mu3
    assert q==[coeff(p,n,j)%(4*H) for j in range(n+1)]
    assert (base(n,b)-q[6])%(4*H)==8*(T%(H//2))
    # Inverse map. Use the actual, unshifted polynomial, plus a single bit.
    y=[0]*3
    for j in range(3,6):
        z=-perm(n,j)//j
        if j==4: z+=3*comb(n,4)
        if j==5: z+=2*comb(n-3,2)*(comb(n,3)-2*y[3])
        assert (p[j]-z)%4==0
        y.append((p[j]-z)//4%H)
    m=((y[3]-(n-2)*(y[3]%2))//2)%2 if n%2 else 0
    y.append(((n-5)*y[5]-4*(n-5)*(n-4)*m)%(H//2))
    z6=coeff(p,n,6)%(4*H)
    diff=(base(n,y)-z6)%(4*H)
    assert diff%8==0
    if diff//H%4//2!=F:
        y[6]+=H//2
    if n%2:
        w=z6//64+(1+(y[3]%2))*(coeff(p,n,7)//64)
        y.append((16*w+2*(n-6)*y[6]-(n-6)*(n-5)*y[5])%H)
    for j in range(len(y),n+1):
        d=n-j+1
        y.append((2*d*y[j-1]-d*(d+1)*y[j-2])%H)
    assert b==y,(n,b,y)
    return tuple(p),F,tuple(b)


def test_signings(quick):
    rng=Random(12292026)
    for n in range(6,14):
        if not quick and n<=7:
            A=(reduced(n,i) for i in range(1<<comb(n-1,2)))
        else:
            K=3 if quick else (180 if n<11 else 38 if n<13 else 15)
            A=(graph(n,[e for e in combinations(range(n),2) if rng.randrange(2)]) for _ in range(K))
        bw={}
        pw={}
        for i,a in enumerate(A):
            p,f,b=eval_pair(a)
            assert bw.setdefault(b,(p,f))==(p,f)
            assert pw.setdefault((p,f),b)==b
        print('bidirectional',n,'signings',i+1,'distinct',len(bw))


def poly(A,B,E,sgn=1):
    return [((a+sgn*b)%E) for a,b in zip(A,B)]


def mul(A,B,E):
    return [sum(x*y for x,y in zip(A[:k+1],B[:k+1][::-1]))%E for k in range(len(A))]


def reciprocal(A,E):
    assert A[0]==1
    C=[1]
    for j in range(1,len(A)):
        C.append(-sum(x*y for x,y in zip(A[1:],C[::-1]))%E)
    return C


def gp(X,Y,E,r=1):
    # D multiplies, walks add.
    return mul(X[0],Y[0] if r>0 else reciprocal(Y[0],E),E),poly(X[1],Y[1],E,r)


def power(X,k,E):
    Y=([1]+[0]*(len(X[0])-1),[0]*len(X[0]))
    while k:
        if k&1:
            Y=gp(Y,X,E)
        X=gp(X,X,E)
        k>>=1
    return Y


@lru_cache(None)
def DA(d,L,cycle=False):
    # d edges; the d=0 case is an isolated vertex.
    a=graph(d+int(not cycle), [(i,i+1) for i in range(d-int(cycle))]+([(d-1,0)] if cycle else []))
    M=[[x>>i&1 for i in range(len(a))] for x in a]
    c=matrix_poly(M)+[0]*L
    w=[1]*len(a)
    h=[0]
    for k in range(1,L):
        w=[sum(x*y for x,y in zip(w,v)) for v in M]
        h.append(sum(w)*(-2)**k)
    return [(-2)**j*c[j] for j in range(L)],h


def Gpath(d,L,E):
    if d==1:
        return DA(1,L)
    return gp(gp(DA(d,L),DA(d-2,L),E),power(DA(d-1,L),2,E),E,-1)


def Gcycle(d,L,E):
    return gp(DA(d,L,True),power(gp(DA(d-2,L),DA(d-1,L),E,-1),d,E),E)


def test_lifts(quick):
    rng=Random(1529)
    for l in range(3,10 if quick else 23):
        E=1<<l
        L=l+2
        for parity in (0,1):
            n=2*(l+7)+parity
            x=power(DA(1,L),0,E)
            for j in range(1,l):
                x=gp(x,power(DA(j,L),rng.randrange(5),E),E)
                if j>=3:
                    x=gp(x,power(DA(j,L,True),rng.randrange(5),E),E)
            def q(u):
                return mul(u[0],[1,-n]+[-a for a in u[1][1:-1]],E)
            def do_y(y,*targets):
                diff=poly(q(gp(x,y,E)),q(x),E,-1)
                assert diff==[E//2 if j in targets else 0 for j in range(L)],(l,n,diff,targets)
            if l==3:
                do_y(DA(1,L),*([3] if parity else []))
            else:
                if parity:
                    do_y(power(DA(1,L),1<<(l-3),E),3)
                else:
                    do_y(Gpath(l-2,L,E),l-1)
                for f in range(3,l-1):
                    Y=gp(Gcycle(f,L,E),power(Gpath(f,L,E),f,E),E,-1)
                    do_y(power(Y,1<<(l-f-2),E),*([f,f+1] if parity else [f]))
        print("lifts through power",l,"PASS")


def tree_group(d,y):
    # Products of path-forest polynomials in two variables. The direct sum
    # operation becomes multiplication. Truncate by total vertex weight.
    N=d+4
    def times(X,Y):
        Z=Counter()
        for (i,p),a in X.items():
            for (j,q),b in Y.items():
                if i+j+p+q<=N:
                    Z[i+j,p+q]+=a*b
        return {k:v for k,v in Z.items() if v}
    def inv(X):
        X=X.copy()
        assert X.pop((0,0))==1
        Z={(0,0):1}
        for _ in range(N//2):
            Z={k:-v for k,v in times(X,Z).items()}
            Z[0,0]=1
        return Z
    edges=[(0,1),(0,2),(0,3)]+[(v-1,v) for v in range(4,d+1)] if y else [(i,i+1) for i in range(d)]
    leaf=[j for j,(a,b) in enumerate(edges) if a==0 and not y or (y and b<=2) or b==d]
    assert len(leaf)==2+int(y)
    def pf(rem):
        H=[e for i,e in enumerate(edges) if i not in rem]
        out=Counter()
        for s in range(1<<len(H)):
            deg=[0]*(d+1)
            for i,(a,b) in enumerate(H):
                if s>>i&1:
                    deg[a]+=1
                    deg[b]+=1
            if max(deg)>2:continue
            k=s.bit_count()
            out[k,deg.count(1)//2]+=1
        return out
    T={(0,0):1}
    for j in range(len(leaf)+1):
        for rem in combinations(leaf,j):
            A=pf(rem)
            T=times(T,inv(A) if j%2 else A)
    return T


def closed_formula(n,j,T):
    return sum((-2)**(i-1)*2**(p-1)*factorial(j-i-1)*comb(n-i-p,j-i-p)*v
               for (i,p),v in T.items() if p and i+p<=j)


def test_pivots(quick):
    for d in range(3,10 if quick else 15):
        Y=tree_group(d,True)
        P=tree_group(d+1,False)
        assert Y[d,2]==-3 and P[d+1,1]==1
        assert all(i+p>=d+2 for T in [Y,P] for i,p in T if p)
        for n in (d+6,d+7):
            z=d+2
            u,v=(closed_formula(n,z,T) for T in [Y,P])
            assert abs(v)==1<<d and u%v==0 and u//v==3
            w=closed_formula(n,z+1,Y)-3*closed_formula(n,z+1,P)
            assert w%(1<<d)==0 and w//(1<<d)%2==(n-z)%2
    print('triangular shifts through',d+3,'PASS')


def law():
    for h in range(1,10):
        vals=[]
        for n in (16,17):
            vals.append(sum(max(0,h-k) for k in steps(n)))
        print('h',h,'NCV bits (even,odd)',*vals)
    assert vals==[39,40]
    # Uniform divisibility estimates on each monomial in the second difference.
    for n in range(7,97):
        for j in range(7,n+1):
            s=steps(n)[j-3] if j<=11 else 9
            for r in range(4,j-1):
                if r==4 or r==5:continue
                z=(1<<(r-1))*perm(n-r,j-r)
                assert not z%(1<<s),(n,j,r,s,z)
    print('finite difference bounds PASS')


if __name__=="__main__":
    fast='--quick' in sys.argv
    law()
    test_lifts(fast)
    test_pivots(fast)
    test_signings(fast)
    print("PASS")
