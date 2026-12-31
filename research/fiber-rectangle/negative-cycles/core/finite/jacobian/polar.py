"""Local coordinates at the poles of A over finite nonzero T."""
from flint import fq_default_poly_ctx,fmpz_mod_poly_ctx,nmod_poly
from pathlib import Path
import sys
BASE = Path(__file__).resolve().parent
SECTIONS = BASE.parent / 'sections'
if not SECTIONS.is_dir():
    SECTIONS = BASE
sys.path.insert(0, str(SECTIONS))
from math import comb


def ctx(p,pol):
    u=fmpz_mod_poly_ctx(p)(list(map(int,pol.coeffs())))
    W=fq_default_poly_ctx(modulus=u)
    F=W.base_field()
    t=F.gen() if pol.degree()>1 else F(-int(pol[0]))
    return W,t


def start(p,R,Q,t,s,cap):
    # z=h^s w, h=T-t. Last column is z^0
    raw=[[(j,m) for j,m in enumerate(row[::-1]) if m and s*j<=cap] for row in R]
    l=len(R)
    a=Q.base_field()
    pw=[t**i for i in range(l)]
    # Shift in T before reversing the variables. Small z-order first.
    c=[[a(0)]*(cap//s+1) for j in range(cap+1)]
    for k,cols in enumerate(raw):
        for n in range(min(k,cap)+1):
            u=comb(k,n)%p
            if not u:continue
            w=pw[k-n]*u
            for j,r in cols:
                if n+j*s<=cap:
                    c[n+j*s][j]+=w*r
    a=[Q(v) for v in c]
    return normalize(a)


def normalize(a):
    return a[next(i for i,v in enumerate(a) if not v.is_zero()):]


def lift(a,Q,y):
    # Replace w by y+h*w', collect powers of h.
    v=[Q.zero() for i in a]
    z=Q.gen()+y
    for i,b in enumerate(a):
        if b.is_zero():continue
        c=b(z)
        for j,m in enumerate(c.coeffs()):
            if i+j>=len(v):break
            if m!=0:v[i+j]=v[i+j]+Q([m])*(Q.gen()**j)
    return normalize(v)


def table(p):
    return [list(map(int,r.split())) for r in (SECTIONS/f'surface{p}.txt').read_text(encoding='ascii').splitlines()]
