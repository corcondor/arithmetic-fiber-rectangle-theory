"""Rigorous full-space residual tests for the h=4 crossing family.

Python 3.10+ standard library, assertions enabled. At most seven workers.
Adapted from ../eighteenth/direct.py. No weak-field input in the solver.
"""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from functools import cache
from itertools import permutations, product
from math import prod, isqrt, comb

if not __debug__:raise RuntimeError("assertions required")

@cache
def orbit_data(sign):
    # Simultaneously permute the rows and the nonconstant column labels.
    cols=[v for v in product((-1,1),repeat=4) if prod(v)==sign and abs(sum(v))!=4]
    d=4+len(cols)
    moves=[]
    for p in permutations(range(4)):
        idx=list(p)+[4+cols.index(tuple(c[p.index(i)] for i in range(4))) for c in cols]
        moves.append(idx)
    types=[]
    ids={}
    for x in product((-1,1),repeat=d):
        if x in ids:continue
        orb={tuple(x[i] for i in p) for p in moves}
        for y in orb:
            assert y not in ids
            ids[y]=len(types)
        types.append((x,len(orb)))
    def adj(x):
        return Counter(ids[x[:i]+(-x[i],)+x[i+1:]] for i in range(d))
    def info(x):
        a,z=x[:4],x[4:]
        return (sum(a),sum(z),-sum(sum(x*y for x,y in zip(a,c))*t
                    for c,t in zip(cols,z)),ids[tuple(-v for v in x)],adj(x))
    rows=[info(x) for x,_ in types]
    assert all(rows[i]==info(x) for x,i in ids.items())
    return rows,[w for x,w in types]

def quotient(sign,N):
    assert N>=9 and N%2
    rows,weight=orbit_data(sign)
    # M copies of the all-minus column and U of the all-plus column
    U=(N-9)//2+(sign==1)
    M=U+1
    keys=[]
    meta=[]
    wt=[]
    for i,(a,b0,c,inv,adj) in enumerate(rows):
        for j in range(M+1):
            for k in range(U+1):
                bj,bk=2*j-M,2*k-U
                b=b0+bj+bk
                if b<0:continue  # take the representative with positive block sum
                assert b>0
                cross=c+a*(bj-bk)
                cost=(a*a+N*N-b*b)//2+cross
                assert cost==0 or cost>=4
                if cost==0:assert b==N and a in (-2,0)
                keys.append((i,j,k))
                meta.append((cost,cross,a))
                wt.append(2*weight[i]*comb(M,j)*comb(U,k))
    assert sum(wt)==2**(N+4)
    p=meta.index((0,-2,-2))
    q=meta.index((0,0,0))
    assert (wt[p],wt[q])==(8,12) and sum(v[0]==0 for v in meta)==2
    ids={key:t for t,key in enumerate(keys)}
    byparity={1:[],-1:[]}
    for i,j,k in keys:
        links=[((r,j,k),w) for r,w in rows[i][-1].items()]
        links.extend([((i,j-1,k),j),((i,j+1,k),M-j),
                      ((i,j,k-1),k),((i,j,k+1),U-k)])
        adj={1:Counter(),-1:Counter()}
        for (r,s,t),w in links:
            if not w:continue
            key=r,s,t
            factor=1
            if key not in ids:
                key=rows[r][3],M-s,U-t
                factor=-1
            adj[1][ids[key]]+=w
            adj[-1][ids[key]]+=w*factor
        assert sum(adj[1].values())==N+4
        for parity in (1,-1):
            byparity[parity].append(tuple((l,w) for l,w in adj[parity].items() if w))
    bundles={}
    for par,A in byparity.items():
        assert dict(A[p])[q]==3 and dict(A[q])[p]==2
        for i,row in enumerate(A):
            for j,c in row:assert wt[i]*c==wt[j]*dict(A[j])[i]
        bundles[par]=A,meta,wt,p,q
    return bundles

def solve(bundle,m,y,start):
    # y is the numerator of y/D. m=1/g.
    A,vals,wt,p,q=bundle
    assert 0<=y<=D and m>=512
    den=m*D
    diag=[m*cost*den+t*y for cost,t,a in vals]
    d=[a*S//den for a in diag]
    hi=[(i,A[i],d[i]) for i,v in enumerate(vals) if v[0]]
    if start is None:
        x=[0]*len(vals)
        x[p]=S
        x[q]=isqrt(6*S*S)//3
        z=d[p]-3*x[q]
    else:x,z=start
    for n in range(140):
        nxt=x[:]
        for i,row,di in hi:
            total=0
            for j,c in row:total+=x[j]*c
            nxt[i]=total*S//(di-z)
        u=sum(c*nxt[j] for j,c in A[p] if j!=q)
        v=sum(c*nxt[j] for j,c in A[q] if j!=p)
        b=u+d[q]-d[p]
        nxt[q]=(isqrt(b*b+12*S*(2*S+v))-b)//6
        nz=d[p]-u-3*nxt[q]
        if abs(nz-z)*TOL*10**6<S:
            err=norm=0
            for i,row in enumerate(A):
                r=(diag[i]*S-nz*den)*nxt[i]-den*S*sum(c*nxt[j] for j,c in row)
                err+=wt[i]*r*r
                norm+=wt[i]*nxt[i]*nxt[i]
            if err*TOL**2<norm*(den*S)**2:
                assert -3*S<nz<-2*S-S//TOL
                return nxt,nz
        x,z=nxt,nz
    raise RuntimeError("residual not reached")

def show(x,d=12):
    assert x>0
    v=round(x*10**d)
    return str(v//10**d)+'.'+str(v%10**d).zfill(d)

def certified(lo,hi,k=12):
    assert 0<lo<=hi and show(lo,k)==show(hi,k)
    return show(lo,k)

def scientific(lo,hi,k=12):
    assert 0<lo<=hi<1
    e=len(str(lo.denominator))-len(str(lo.numerator))
    if lo*10**e<1:e+=1
    return certified(lo*10**e,hi*10**e,k)+'e-'+str(e)

def check_shift(N):
    # Independent verification of the two layer averages at h=4.
    def weight(r,sign):
        cols=[v for v in product((-1,1),repeat=4) if prod(v)==sign]
        cols+=[(-1,)*4]*((N-7)//2)+[(1,)*4]*((N-9)//2)
        q=[sum(x*y for x,y in zip(v,c)) for v in product((-1,1),repeat=4)
                  if v.count(1)==r for c in cols]
        return sum(Q(1,2*(N-1+t)) for t in q)/comb(4,r)
    a=Q(1,4)+sum(weight(2,s)-weight(1,s) for s in (1,-1))/4
    assert a==Q(1,4)+Q(15-N,2*(N-3)*(N-1)*(N+1))
    return a

def gamma(N,sign):
    # Independent weak-field comparison, separate from solve and find
    q=(-4,0,4) if sign==1 else (-2,0,2)
    counts=(1,N-2,1) if sign==1 else (4,N-8,4)
    @cache
    def path(i):
        t=sum(i)
        if not t:return Q(1)
        v=sum(x*path(i[:j]+(x-1,)+i[j+1:]) for j,x in enumerate(i) if x)
        cost=2*(t*(N-t)+sum(x*y for x,y in zip(q,i)))
        return v/cost if t<N else v
    return path(counts)

def run(task):
    global S,TOL,D
    N,m=task
    assert 9<=N<=25 and N%2 and m>=512
    digits=max(90,5*N+15)
    TOL=10**digits
    S=TOL*10**24
    D=TOL*10**4
    R=10**20
    systems=[quotient(sign,N) for sign in (1,-1)]
    results={}
    def diff(parity,n):
        if (parity,n) not in results:
            close=min(results,key=lambda t:abs(t[1]-n)+(t[0]!=parity)*D,default=None)
            start=results[close] if close else [None,None]
            results[parity,n]=[solve(B[parity],m,n,v) for B,v in zip(systems,start)]
        a,b=results[parity,n]
        return Q(a[1]-b[1],S)
    def find(parity,seed=None):
        a,b=0,D
        u,v=diff(parity,a),diff(parity,b)
        assert u<-Q(2,TOL) and v>Q(2,TOL)
        for i in range(20):
            t=seed if i==0 and seed else round(b-(b-a)*v/(v-u))
            w=diff(parity,t)
            if abs(w)<Q(10**7,TOL):
                assert diff(parity,t-R)<-Q(4,TOL)
                assert diff(parity,t+R)>Q(4,TOL)
                return t
            a,b,u,v=b,t,v,w
        raise RuntimeError("secant did not converge")
    y0=find(1)
    y1=find(-1,y0)
    delta=y0-y1
    assert delta>2*R
    gaps=[Q(y[1]-x[1],S) for x,y in zip(results[1,0],results[-1,0])]
    tol=Q(2,TOL)
    assert min(gaps)>tol
    gap=sum(gaps)/2
    root=isqrt(6*S*S)
    lo=Q((delta-2*R)*S,D*m*m*N*(root+1))/(gap+tol)
    hi=Q((delta+2*R)*S,D*m*m*N*root)/(gap-tol)
    a,b=gamma(N,1),gamma(N,-1)
    c=Q(192,prod(N+2*j-5 for j in range(5)))
    target=2*(a-b)/(c*N*(a+b))
    assert hi<target
    shift=check_shift(N)
    return (f'N={N} spins={N+4} g=1/{m} dimension={2**(N+4)}\n'
      f'  cells per parity {len(systems[0][1][0])} {len(systems[1][1][0])}\n'
      f'  residual < 1e-{digits} in units of Jg\n'
      f'  y centers / 10^{digits+4}, radius 1e-{digits-16}\n'
      f'  even {y0}\n  odd  {y1}\n'
      f'  (eta_0-1)/g^2 {certified(Q(y0-R,D),Q(y0+R,D))}\n'
      f'  weak-field alpha {shift}\n'
      f'  eta_0-eta_1 {scientific(Q(delta-2*R,D*m*m),Q(delta+2*R,D*m*m))}\n'
      f'  mean dimensionless gap {scientific((gap-tol)/m,(gap+tol)/m)}\n'
      f'  mean gap / (mean gamma g^N) {certified((gap-tol)*m**(N-1)*2/(a+b),(gap+tol)*m**(N-1)*2/(a+b))}\n'
      f'  crossing ratio {certified(lo,hi)}\n'
      f'  weak-field X(4,{N}) {show(target)}')

if __name__=='__main__':
    tasks=[(N,m) for N in range(9,26,2) for m in (512,2048)]
    with ProcessPoolExecutor(max_workers=7) as pool:
        for line in pool.map(run,tasks):print(line,flush=True)
