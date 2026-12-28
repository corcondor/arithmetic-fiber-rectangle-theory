"""Exact Fourier, spectral and local perturbation checks. Use python -B bridge.py."""
from collections import Counter
from itertools import combinations, permutations
from math import comb, factorial
from pathlib import Path
from sys import path

def mat(n,x,edges=None):
    S = [[(1 if i!=j else 0) for i in range(n)] for j in range(n)]
    if edges is None:
        edges = [e for i,e in enumerate(combinations(range(n),2)) if (x>>i)&1]
    for i,j in edges: S[i][j]=S[j][i]=-1
    return S

def simple(S):
    n=len(S)
    signs={}
    for k in range(3,n+1):
        for V in combinations(range(n),k):
            w=0
            for perm in permutations(V[1:]):
                z=1
                for u,v in zip((V[0],)+perm,perm+(V[0],)): z*=S[u][v]
                w+=z
            signs[sum(1<<i for i in V)]=w
    return signs

def series(S,v,L,T=None):
    # Vector at the eigenvalue tending to 1, with component v fixed equal to 1.
    V=range(len(S)) if T is None else T
    n=len(S)
    u=[[int(j==v) for j in range(n)]]
    h=[1]
    for k in range(1,L+1):
        w=[0]*n
        for i in V: w[i]=sum(S[i][j]*u[-1][j] for j in V)
        h.append(w[v])
        for i in V:
            w[i]=0 if i==v else w[i]-sum(h[q]*u[k-q][i] for q in range(1,k))
        u.append(w)
    return h

def mixed(S):
    n=len(S); c=simple(S)
    for v in range(n):
        Y={}
        for T in range(1<<n):
            if T>>v&1:
                Y[T]=series(S,v,n,[i for i in range(n) if T>>i&1])
        for i in range(n):
            if i==v: continue
            for mask in Y:
                if mask>>i&1:
                    Y[mask]=[a-b for a,b in zip(Y[mask],Y[mask^(1<<i)])]
        for mask,w in c.items():
            if (mask>>v)&1:
                k=mask.bit_count()
                assert Y[mask][k]==w and not any(Y[mask][1:k])

def fwht(f):
    a=f.copy(); n=len(a); j=1
    while j<n:
        for i in range(0,n,2*j):
            for x in range(i,i+j):
                y=x+j
                a[x],a[y]=a[x]+a[y],a[x]-a[y]
        j*=2
    return a

def fourier(n,L):
    edges=list(combinations(range(n),2))
    N=1<<len(edges)
    c={k:set() for k in range(3,n+1)}
    for k in c:
        for V in combinations(range(n),k):
            for w in permutations(V[1:]):
                mask=sum(1<<edges.index(tuple(sorted(e))) for e in zip((V[0],)+w,w+(V[0],)))
                c[k].add(mask)
    for k in c:
        f=fwht([sum((s&x).bit_count()%2 for s in c[k]) for x in range(N)])
        assert f[0]*2==N*len(c[k])
        for i in range(1,N):assert -2*f[i]==N*int(i in c[k])
    # Recover low-order spectral coefficients as signed multilinear polynomials.
    Q=[[] for _ in range(L+1)]
    for x in range(N):
        S=mat(n,x)
        for k,w in enumerate(zip(*(series(S,v,L) for v in range(n)))):
            Q[k].append(sum(w))
    for k in range(3,L+1):
        F=fwht(Q[k])
        assert all(q%N==0 for q in F)
        aux=Counter()
        for i,x in enumerate(F):
            if not i or not x:continue
            d=Counter(z for j,e in enumerate(edges) if i>>j&1 for z in e)
            assert all(v%2==0 for v in d.values())
            aux[(tuple(sorted(d.values())),x//N)]+=1
        print(n,k,[(s,a,b) for (s,a),b in sorted(aux.items())])
    print("Full transform PASS",n,N)

if __name__=="__main__":
    assert __debug__
    for n in [3,4,5]:fourier(n,10)
    for n in range(3,8):
        for x in range(0,1<<(n*(n-1)//2),max(1,(1<<(n*(n-1)//2))//9)):
            mixed(mat(n,x))
    print("Exact mixed coefficients PASS")

def compact(n,z,top=0):
    return mat(n,0,[(i,j) for j in range(2,n) for i in range(1,j)
                    if (z>>((j-1)*(j-2)//2+i-1)&1 if j<12 else top>>i&1)])

def info(S):
    n=len(S);inc=[0]*n;edge=[];book=0
    for i,j in combinations(range(n),2):
        tri=[S[i][x]*S[x][j]*S[j][i] for x in range(n) if x!=i and x!=j]
        t=tri.count(-1); edge.append(t);inc[i]+=t;inc[j]+=t
        book+=sum(a*b*c==-1 for a,b,c in combinations(tri,3))
        for s in [-1,1]:
            second=sum((S[x][i]+s*S[i][j]*S[x][j])**2 for x in range(n) if x!=i and x!=j)//2
            assert second==(2*t if s<0 else 2*(n-2-t))
    h=[t//2 for t in inc]
    r=[series(S,v,10) for v in range(n)]
    assert all((n-1)*(n-2)-4*h[i]==r[i][3] for i in range(n))
    return sorted(h),sorted(edge),book,[sum(j) for j in zip(*r)]

def cycle_vector(S):
    # Signed sum by ordered paths with a fixed minimum vertex, no use of the eigenvalue expansion.
    n=len(S)
    z=[0]*(n+1)
    for v in range(n-2):
        D={(1<<v,v):1}
        for k in range(2,n+1-v):
            nxt={}
            for (U,t),a in D.items():
                for u in range(v+1,n):
                    if not U>>u&1:
                        key=U|1<<u,u
                        nxt[key]=nxt.get(key,0)+a*S[t][u]
            D=nxt
            if k>=3:z[k]+=sum(a*S[u][v] for (_,u),a in D.items())
    return [(comb(n,k)*factorial(k-1)-z[k])//4 for k in range(3,n+1)]

def verify(S):
    n=len(S);a,h,k,x=info(S);y=info(mat(n,0))[3]
    b=[0,0,0]+cycle_vector(S)+[0]*7
    d=[0,0,0,12*b[3],16*b[4],20*b[5]-60*b[3],24*b[6]-240*b[4],
       28*b[7]-560*b[5]+(1512-420*n)*b[3]-168*k]
    assert all(y[i]-x[i]==d[i] for i in range(3,8))
    return b[3:n+1],a,h,k,x

def pair(n,A,B):
    u,v=verify(A),verify(B)
    assert u[0]==v[0]
    print('n',n,'b',u[0])
    for S,(b,h,e,k,x) in zip([A,B],[u,v]):
        print('negative',','.join(str(i)+'-'+str(j) for i,j in combinations(range(n),2) if S[i][j]<0))
        print("t_v",h,"edge histogram",[e.count(j) for j in range(n-1)],"book",k)
        print("sum of coefficients, orders 3..10",x[3:])
    print('difference of sums at orders 3..10',[x-y for x,y in zip(u[-1][3:],v[-1][3:])])
    return u,v

def rectangles(q):
    # W = unnormalised Walsh transform. Test both mixed-difference formulae
    # and the sixth-order response directly with no length-six cycle expansion.
    E=[(i,j) for i,j in combinations(range(q),2)]
    planes=[a for a in combinations(range(q),4) if a[0]^a[1]^a[2]^a[3]==0]
    n=2*q+1
    def calc(z):
        g=[1-2*((z>>i)&1) for i in range(q)]
        w=fwht(g)
        neg=[a for a in planes if sum(g[i]<0 for i in a)%2]
        A=len(neg);B=sum(0 in a for a in neg)
        assert 48*q*A==q**4-sum(x**4 for x in w)
        assert 12*q*B==q**3-sum(x**3 for x in w)
        S=mat(n,0)
        for u in range(q):
            for j in range(q+1):
                y=j%q;S[u][q+j]=S[q+j][u]=g[y]*(-1)**((u&y).bit_count())
        return A+B,[sum(w) for w in zip(*(series(S,v,6) for v in range(n)))]
    ref=calc(0)[1]
    for z in range(0,1<<q,2):
        r,y=calc(z)
        assert ref[:6]==y[:6] and y[6]-ref[6]==144*q*r
    print('q',q,'rectangle and perturbation checks',1<<(q-1),'PASS')

if __name__=='__main__':
    u,v=pair(8,compact(8,201927),compact(8,1968255))
    assert u[-1][7]-v[-1][7]==-5376
    u,v=pair(10,compact(10,747750463),compact(10,35608642623))
    assert u[1]==v[1] and u[-1][7]-v[-1][7]==-5376 and (u[3],v[3])==(1244,1276)
    trees=[[[0,8],[0,1],[1,2],[1,5],[2,3],[2,4],[5,6],[5,7],[8,9],[8,11],[9,10]],[[0,6],[0,10],[0,1],[1,2],[1,5],[2,3],[2,4],[6,7],[7,8],[7,9],[10,11]]]
    u,v=pair(12,*(mat(12,0,T) for T in trees))
    assert u[2]==v[2] and u[1]!=v[1]
    for q in [4,8]:rectangles(q)
    print('PASS')
