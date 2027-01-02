"""A fixed choice and a nonzero kernel vector. Run python -B fixed.py."""
from pathlib import Path
import sys
from math import gcd, prod
from functools import cache
from fractions import Fraction as Q

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'fourth'))
from intervals import lie
from seeds import gap_polynomials, companion, jet
from mixed_check import flow
from direct import grid_test, repeat

P = gap_polynomials()

@cache
def depth(x):
    return len(P[x][0][0]) if isinstance(x,str) else depth(x[0])+depth(x[1])

@cache
def ev(x,y):
    """Integer evaluation away from the quadratic grid."""
    if isinstance(x,str):
        return sum(c*prod((b-a)**m for a,b,m in zip(y,y[1:],powers))
                   for powers,c in P[x])
    f,g=x
    a,b=depth(f),depth(g)
    def insert(f,g,a,b):
        return sum((ev(f,y[j:j+a+1])-ev(f,y[j+1:j+a+2])) *
                   ev(g,y[:j+1]+y[j+a+1:]) for j in range(b))
    return (insert(f,g,a,b)-insert(g,f,b,a) +
            ev(g,y[:b+1])*ev(f,y[b:])-ev(f,y[:a+1])*ev(g,y[a:]))

def main():
    E=P['E']
    K=companion(E)
    f=jet(E)
    assert f==-3440
    a,b=[],[]
    for s in range(7):
        x,y=jet(E,s+1,2),jet(K,s+1,2)
        assert x.denominator==y.denominator==1
        a.append(int((4*s*x-2*s*f)%7))
        b.append(int(4*s*y%7))
    assert a==[0,0,0,3,1,2,0] and b==[0,0,1,0,5,4,0]
    print('mixed factors at residues 0..6',a,b)
    N=100
    h={i:v for i,v,_ in lie(N)}
    g={i:Q(v,2**(i-1)) for i,v in h.items()}
    k={i:Q(-4*i,i+1)*g[i] for i in h}
    assert all(v.denominator==1 for v in [*g.values(),*k.values()])
    for d in (g,k):
        print('initial',*[int(d[i]%7) for i in range(1,15)])
    assert [g[i]%7 for i in range(1,15)]==[1,3,5,3,4,0,3,0,1,4,4,6,0,0]
    assert k[6]%7==1 and k[13]%7==0
    assert [g[i+7]*pow(int(g[i]),-1,7)%7 for i in (2,3,4,5)]==[5,5,6,5]
    for s,(ks,dks) in enumerate(flow(N-4),1):
        r=s+4
        assert ks==k[s]
        km=5*jet(K)*dks-(s+1)*ks*jet(K,s+1,2)
        fm=-Q(r+1,4*r)*km
        assert km.denominator==fm.denominator==1
        assert fm%7==a[s%7]*g[s]%7 and km%7==b[s%7]*g[s]%7
        for c in (1,3,5):
            assert ((g[r]+c*fm)%7 if s%7!=2 else (k[r]+c*km)%7)
        if r<=9:
            assert grid_test(('E',repeat(s-1,'B')))[0]==fm*2**(r-1)
            assert grid_test(repeat(r-1,'B'))[0]==h[r]
            print('r, L_G, L_H, L_fixed',r,h[r],int(fm*2**(r-1)),int((fm+g[r])*2**(r-1)))
    print('All three fixed choices passed through depth',N)
    A,B=repeat(4,'B'),('E','B')
    la,lb=grid_test(A)[0],grid_test(B)[0]
    m,n=lb//gcd(la,lb),la//gcd(la,lb)
    pts=(0,1,2,4,8,16)
    x,y=ev(A,pts),ev(B,pts)
    assert m*la-n*lb==0 and m*x-n*y!=0
    print('kernel coefficients',m,-n,'evaluation at',pts,'values',x,y,'combination',m*x-n*y)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    main()
