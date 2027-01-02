"""A bounded space of differentials containing all regular ones.
The exponents are in A=u*rho, B=u^2*v, U=u^2. All tests are exact.
"""
from math import comb, gcd
from itertools import combinations, product
from pathlib import Path
import sys
BASE = Path(__file__).resolve().parent
SECTIONS = BASE.parent / 'sections'
if not SECTIONS.is_dir():
    SECTIONS = BASE
sys.path.insert(0, str(SECTIONS))
from flint import nmod_mpoly_ctx, nmod_poly
from direct import time_series

# Points on the support are only used to SUGGEST normals. For the box below,
# the maxima and minima for each normal use ALL terms in the equations.
MARKS = {
    17: [[[7,0,8],[7,0,6],[6,1,8],[6,1,6],[4,2,5],[4,0,7],[2,0,8],[0,5,6],[0,5,4],[0,1,8]],[[8,0,9],[8,0,7],[7,0,6],[3,3,5],[2,4,7],[2,4,5],[1,4,7],[1,3,6],[1,0,9],[0,5,6],[0,5,5],[0,3,7]]],
    29: [[[13,0,14],[13,0,12],[12,1,14],[12,1,12],[11,0,10],[10,0,10],[8,2,9],[2,0,14],[0,9,10],[0,9,8],[0,8,7],[0,1,14]],[[14,0,15],[14,0,13],[11,0,10],[3,6,8],[2,8,11],[2,8,9],[1,8,11],[1,7,8],[1,0,15],[0,9,10],[0,9,8],[0,8,8],[0,3,13]]],
    41: [[[19,0,20],[19,0,18],[18,1,20],[18,1,18],[15,0,14],[14,0,14],[12,2,13],[2,0,20],[0,13,14],[0,13,12],[0,11,10],[0,1,20]],[[20,0,21],[20,0,19],[15,0,14],[3,9,11],[2,12,15],[2,12,13],[1,12,15],[1,10,11],[1,0,21],[0,13,14],[0,13,12],[0,12,11],[0,11,11],[0,3,19]]],
}


def diff(a,b):
    return tuple(i-j for i,j in zip(a,b))


def cross(a,b):
    i,j,k=a
    x,y,z=b
    c=(j*z-k*y,k*x-i*z,i*y-j*x)
    t=gcd(*c)
    return tuple(z//t for z in c) if t else None


def dot(a,b):
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]


def equations(p):
    R,V,U=nmod_mpoly_ctx.get(('r','v','u'),p,'lex').gens()
    J=[R,V]
    S=[0]
    for k in range(p):
        S.append(sum((int(comb(k,j)%p)*J[j]*J[k-j] for j in range(k+1)),0))
        J.append(2*(J[k]-U*S[-1]-k*S[-2]))
    def terms(d):
        u={}
        for tup,c in J[d].to_dict().items():
            i,j,k=map(int,tup)
            v=d+1-i-2*j+k
            assert v>=0 and v%2==0
            u[i,j,v//2]=int(c)
        assert len(u)==len(J[d].to_dict())
        return u
    f,g=terms(p),terms(p+1)
    # The Laurent ideal has no height-one component.
    r,v,u=nmod_mpoly_ctx.get(('r','v','u'),p,'lex').gens()
    def mp(z):
        return sum(c*r**i*v**j*u**k for (i,j,k),c in z.items())
    assert len(mp(f).gcd(mp(g)).to_dict())==1
    return f,g


def window(p,f,g):
    assert all(all(tuple(t) in h for t in subset) for subset,h in zip(MARKS[p], (f,g)))
    # Four affinely independent exponents in each support.
    for part in MARKS[p]:
        origin=part[0]
        delta=[diff(y,origin) for y in part[1:]]
        assert any(cross(u,v) and dot(cross(u,v),w) for u,v,w in combinations(delta,3))
    a,b=MARKS[p]
    dirs=[sorted(set(diff(t,s) for t,s in combinations(l,2))) for l in (a,b)]
    ns={(1,0,0),(0,1,0),(0,0,1)}
    for L in dirs:
        for w,v in combinations(L,2):
            n=cross(w,v)
            if n:ns.add(n)
    for w,v in product(*dirs):
        n=cross(w,v)
        if n:ns.add(n)
    # A valid extra inequality can only cut down this outer approximation.
    fac=[]
    for t in ns:
        for n in (t,tuple(-i for i in t)):
            def face(h):
                v=max(dot(y,n) for y in h)
                z=[y for y in h if dot(y,n)==v]
                return v,[diff(y,z[0]) for y in z[1:]]
            u,i=face(f)
            v,j=face(g)
            if any(cross(x,y) for x,y in combinations(i+j,2)):
                fac.append((n,u+v))
    fac=sorted(set(fac))
    box=[]
    for i in range(3):
        a,b=[min(k[i] for k in t) for t in (f,g)]
        c,d=[max(k[i] for k in t) for t in (f,g)]
        box.append(range(a+b+1,c+d))
    pts=[q for q in product(*box) if all(dot(q,n)<v for n,v in fac)]
    assert min(min(q) for q in pts)>0 and max(q[2] for q in pts)<p
    return fac,pts


def images(p,pts,f,g,n):
    """Rows in the numerator convention after the first Cartier step.

    Store only bytes for these rows. The denominator J_0 has J0(T^p)=J(T).
    """
    m=p*(n-1)+1
    A=time_series(m,p)
    B=-A-2*A.derivative().left_shift(1)
    c=[nmod_poly([],p) for i in range(4)]
    work={}
    for t,h in enumerate((f,g)):
        for (i,j,k),u in h.items():
            r=p//2+t-k
            assert r>=0
            if i:work.setdefault((i-1,j),[]).append((2*t,r,i*u%p))
            if j:work.setdefault((i,j-1),[]).append((2*t+1,r,j*u%p))
    rows={}
    for j,(u,v,w) in enumerate(pts):
        rows.setdefault((u-1,v-1),[]).append((j,p-w))
    ans=[None]*len(pts)
    keys=set(work)|set(rows)
    base=nmod_poly([1],p)
    for i in range(max(i for i,j in keys)+1):
        h=base
        last=max((j for r,j in keys if r==i),default=-1)
        for j in range(last+1):
            for t,r,u in work.get((i,j),[]):
                c[t]=c[t]+h.left_shift(r)*u
            for idx,shift in rows.get((i,j),[]):
                ans[idx]=b'\0'+bytes(int(h[p*l-shift]) for l in range(1,n))
            if j<last:
                h=(h*B).truncate(m)
        base=(base*A).truncate(m)
    d=(c[0]*c[3]-c[1]*c[2]).truncate(m)
    assert d[0] and not d.derivative()
    t=nmod_poly([int(d[i*p]) for i in range(n)],p)
    return ans,t
