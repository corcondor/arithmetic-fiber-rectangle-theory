"""Direct finite transverse field check of the 13-spin crossing ratio.

No excited-state path sums. Adapted from ../../spectrum.py for variable eta,
using parity reduction and integer residuals in the full configuration space.
Run with Python 3.10 or later, assertions enabled.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import prod, isqrt

if not __debug__:raise RuntimeError("assertions required")
S=10**105                 # vector scale
TOL=10**80                # reciprocal residual bound
D=10**84                  # grid for y = m^2(eta-1)
R=10**30                  # bracket radius on that grid
L=13
N=1<<L
FULL=N-1

def labels(items):
    index={}
    return [index.setdefault(key,len(index)) for key in items]

def quotient(sign):
    columns=[c for c in product((-1,1),repeat=4) if prod(c)==sign]
    columns.append((-1,)*4)
    # (classical cost at equal coupling, cross derivative, signed ground layer)
    data=[]
    for u in range(N):
        spins=[1-2*((u>>i)&1) for i in range(L)]
        a,b=spins[:4],spins[4:]
        cross=-sum(sum(x*y for x,y in zip(a,c))*z for c,z in zip(columns,b))
        cost=38+(sum(a)**2-4)//2-(sum(b)**2-9)//2+cross
        assert cost==0 or cost>=4
        layer=0
        if cost==0:
            assert abs(sum(b))==9
            layer=a.count(b[0])*b[0]
            assert abs(layer) in (1,2)
        data.append((cost,cross,layer))
    neighbors=[[u^(1<<i) for i in range(L)] for u in range(N)]
    lab=labels(data)
    while True:
        new=labels((lab[u],tuple(sorted(lab[i] for i in v))) for u,v in enumerate(neighbors))
        if new==lab:break
        lab=new
    size=max(lab)+1
    rows=[None]*size
    for u,j in enumerate(lab):
        record=data[u],lab[u^FULL],tuple(sorted(Counter(lab[i] for i in neighbors[u]).items()))
        if rows[j] is None:rows[j]=record
        assert rows[j]==record
    w=Counter(lab)
    assert all(i!=inv and w[i]==w[inv] for i,(_,inv,_) in enumerate(rows))
    chosen=[i for i,(v,inv,_) in enumerate(rows) if v[2]>0 or (not v[2] and i<inv)]
    pair={i:(k,1) for k,i in enumerate(chosen)}
    pair.update({rows[i][1]:(k,-1) for k,i in enumerate(chosen)})
    vals=[rows[i][0] for i in chosen]
    p=vals.index((0,-2,1))
    q=vals.index((0,0,2))
    assert sum(cost==0 for cost,t,b in vals)==2 and (w[chosen[p]],w[chosen[q]])==(4,6)
    wt=[2*w[i] for i in chosen]
    assert sum(wt)==8192
    bundles={}
    for parity in (1,-1):
        A=[]
        for i in chosen:
            row=Counter()
            for j,a in rows[i][2]:
                k,eps=pair[j]
                row[k]+=a*(1 if eps==1 else parity)
            A.append(tuple((k,v) for k,v in row.items() if v))
        assert dict(A[p]).get(q)==3 and dict(A[q]).get(p)==2
        for i,row in enumerate(A):
            for j,c in row:
                assert wt[i]*c==wt[j]*dict(A[j])[i]
        bundles[parity]=(A,vals,wt,p,q)
    return bundles

def solve(bundle,m,y):
    # m=1/g, eta=1+y/(D*m*m). The exact scaled diagonal is m*cost+t*y/(D*m).
    A,vals,wt,p,q=bundle
    assert 0<=y<=D and m>=128
    den=m*D
    diag=[m*cost*den+t*y for cost,t,b in vals]
    d=[a*S//den for a in diag]
    hi=[i for i,v in enumerate(vals) if v[0]]
    x=[0]*len(vals)
    x[p]=S
    x[q]=isqrt(6*S*S)//3
    z=d[p]-3*x[q]
    for n in range(120):
        nxt=x[:]
        for i in hi:
            nxt[i]=sum(c*x[j] for j,c in A[i])*S//(d[i]-z)
        u=sum(c*nxt[j] for j,c in A[p] if j!=q)
        v=sum(c*nxt[j] for j,c in A[q] if j!=p)
        b=u+d[q]-d[p]
        nxt[q]=(isqrt(b*b+12*S*(2*S+v))-b)//6
        nz=d[p]-u-3*nxt[q]
        if abs(nz-z)*10**86<S:
            # This residual uses the unrounded diagonal at the exact rational y/D.
            err=norm=0
            for i,row in enumerate(A):
                r=(diag[i]*S-nz*den)*nxt[i]-den*S*sum(c*nxt[j] for j,c in row)
                err+=wt[i]*r*r
                norm+=wt[i]*nxt[i]*nxt[i]
            if err*TOL**2<norm*(den*S)**2:
                assert -3*S<nz<-2*S-S//TOL
                return Q(nz,S)
        x,z=nxt,nz
    raise RuntimeError("residual not reached")

def show(x,d=12):
    assert x>0
    v=round(x*10**d)
    return str(v//10**d)+'.'+str(v%10**d).zfill(d)

def certified(lo,hi,k=12):
    assert 0<lo<=hi and show(lo,k)==show(hi,k)
    return show(lo,k)

def run(m):
    results={}
    def gapdiff(parity,n):
        if (parity,n) not in results:
            results[parity,n]=[solve(B[parity],m,n) for B in systems]
        a,b=results[parity,n]
        return a-b
    def find(parity):
        a,b=0,D
        u,v=gapdiff(parity,a),gapdiff(parity,b)
        assert u<-Q(2,TOL) and v>Q(2,TOL)
        for _ in range(20):
            t=round(b-(b-a)*v/(v-u))
            w=gapdiff(parity,t)
            if abs(w)<Q(1,10**71):
                assert gapdiff(parity,t-R)<-Q(4,TOL)
                assert gapdiff(parity,t+R)>Q(4,TOL)
                return t
            a,b,u,v=b,t,v,w
        raise RuntimeError("secant did not converge")
    y0,y1=find(1),find(-1)
    delta=y0-y1
    assert delta>2*R
    # The scaled eigenvalues equal m*(e+38).
    gap=sum(y-x for x,y in zip(results[1,0],results[-1,0]))/2
    tol=Q(2,TOL)
    assert gap>tol
    root=isqrt(6*S*S)
    lo=Q((delta-2*R)*S,D*m*m*9*(root+1))/(gap+tol)
    hi=Q((delta+2*R)*S,D*m*m*9*root)/(gap-tol)
    print('g 1/'+str(m))
    print('  grid centers even, odd',y0,y1)
    print('  (eta_0-1)/g^2',certified(Q(y0-R,D),Q(y0+R,D)))
    print('  (eta_0-eta_1)/g^8',certified(Q((delta-2*R)*m**6,D),Q((delta+2*R)*m**6,D),18))
    print('  mean gap / g^9',certified((gap-tol)*m**8,(gap+tol)*m**8,18))
    print('  crossing ratio',certified(lo,hi))
    return lo,hi

if __name__=='__main__':
    systems=[quotient(sign) for sign in (1,-1)]
    print('cells per parity',*[len(B[1][0]) for B in systems])
    previous=None
    for m in (128,512,2048,8192,32768):
        lo,hi=run(m)
        target=Q(44452468255480,71153934437607)
        distance=max(abs(lo-target),abs(hi-target))
        if previous is not None:assert distance<previous
        previous=distance
    print('weak-field target',show(target))
    print('full-space residual below 1e-80 in units of Jg at all trial points')
