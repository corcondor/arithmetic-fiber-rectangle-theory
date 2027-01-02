"""Integer and exponent audits for E.29. Not a proof of asymptotics."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd
if not __debug__:
    raise RuntimeError("enable assertions")


def cross(x,y):
    a,b,c=x
    d,e,f=y
    return b*f-c*e,c*d-a*f,a*e-b*d


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def det(a,b,c):
    return dot(cross(a,b),c)


def scale(a,b):
    return tuple(a*x for x in b)


def primitive_and_lifts(m,z):
    # Verify exact covolume in a fundamental residue square. Check the
    # primitive direction and all integral lifts, including signs and gcd>1.
    e=Counter()
    for s in product(range(-m,m+1),repeat=3):
        if min(map(abs,s))==0 or max(map(abs,s))!=abs(s[0]):continue
        g=gcd(*s)
        a=tuple(x//g for x in s)
        assert gcd(*a)==1
        n=abs(a[0])
        r=Counter((i*a[1]+j*a[2])%n for i,j in product(range(n),repeat=2))
        assert r==Counter({i:n for i in range(n)})
        e['directions']+=1
        if a[0]<0 or g>2:continue
        lifts={}
        for q in product(range(-z,z+1),repeat=3):
            b=cross(a,q)
            assert dot(a,b)==0
            p=lifts.setdefault(b,q)
            d,r=divmod(q[0]-p[0],a[0])
            assert r==0 and all(v-u==w for u,v,w in zip(p,q,scale(d,a)))
            e['lifts']+=1
            e['other']+=p!=q
    assert e['other']>0
    print("primitive vectors",sorted(e.items()))


def reconstruction(m,cap):
    # Start with three parameter values. Form every admissible shift
    # in a small integer box, use every independent triple to recover them.
    z=Counter()
    for L in range(1,cap):
        for D in range(-cap,cap+1):
            if not D:continue
            for W in range(1,cap+1):
                if not W:continue
                rows=[]
                for s,t in product(range(1,m+1),range(-m,m+1)):
                    v=L-2*s*t
                    if not t or not v:continue
                    q,r=divmod(t*D-s*W,v)
                    if r or not q or q%2:continue
                    if D==2*s*s or L*D==2*s*s*W or L*W==2*t*t*D:continue
                    assert L*q+s*W==t*(D+2*s*q)
                    assert (L*D-2*s*s*W)%v==0 and (2*t*t*D-L*W)%v==0
                    g=gcd(s,t)
                    f=L*((t//g)*D-(s//g)*W)
                    assert f and f%v==0
                    rows.append((q,-t,s,2*s*t*q))
                    z['rows']+=1
                for ordered in combinations(rows,3):
                    q,t,s,v=zip(*ordered)
                    delta=det(q,t,s)
                    if not delta:
                        z['dependent']+=1
                        continue
                    assert (det(v,t,s),det(q,v,s),det(q,t,v))==scale(delta,(L,D,W))
                    z['independent']+=1
                    z['nonprimitive']+=gcd(*s)>1
    assert z['dependent'] and z['independent'] and z['nonprimitive']
    print("recovery by three shifts",sorted(z.items()))


def verify_cells(m):
    # The one-sided binning after (V.9), without using the determinant.
    # Include negative ell, signed shifts, repeated and zero entries.
    pool=defaultdict(list)
    for y in product(range(m+1),repeat=4):
        a,b,c,d=map(lambda u:u*u,y)
        if a!=b and c!=d and a-b!=c-d:
            pool[a-b-c+d].append((a-b,a-c))
    z=Counter()
    n=2*m+1
    for L,points in pool.items():
        for s,t in product([-3,-2,-1,1,2,3],repeat=2):
            u=L-2*s*t
            if not u:continue
            bins=defaultdict(list)
            for d,w in points:
                h=t*(d-L)-s*w
                key=h%(2*u),(u*d+2*s*h)//(n*u),h//(n*u)
                bins[key].append((d,w,h))
            for values in bins.values():
                for (d,w,h),(dd,ww,hh) in combinations(values,2):
                    D,W=d-dd,w-ww
                    q,r=divmod(h-hh,u)
                    assert not r and q%2==0 and abs(q)<n
                    assert (D+2*s*q)*u==L*D-2*s*s*W
                    assert abs(D+2*s*q)<n and L*q+s*W==t*(D+2*s*q)
                    z["bin pairs"]+=1
                    z["nonzero quotient"]+=q!=0
    assert z["nonzero quotient"]
    print("integer cells",sorted(z.items()))


def exponents():
    a=F(5,9)
    xi=F(4,45)
    r=1-a
    w=r+xi
    assert max(3+F(27,5)*a,4+3*a,5+a)==6
    assert 6+2*r<=7-xi
    c=r+3*max(0,2*w-1)
    assert c==F(29,45) and (c+7+14+6)/4==7-xi
    assert F(1,12)<xi
    v=F(1,6)
    assert 4*v<1 and 3*v<1 and 3+8*v==4+2*v
    assert (5+7-v)/2==6-F(1,12) and 5+F(13,16)<6-F(1,12)
    count=0
    # Sizes measured relative to H (in the exponents). The proof uses
    # max and min inequalities over all real exponents, not just this grid.
    for s,k,l in product(range(13),range(25),range(-12,25)):
        J=max(0,12-l,k-l)
        R=min(12,max(0,24-l))
        assert l+R+min(0,max(l,12)-k)+J<=24
        t=min(0,max(l,s)-k)+min(0,s-l)
        assert t<=min(0,s-k)
        assert 3*s+3*k+t+2*max(0,k-l)-2*J<=4*s+2*k<=96
        count+=1
    print("exponent checks",count,"line",c,"opposite",xi,"equal",v/2)


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("--quick",action="store_true")
    quick=ap.parse_args().quick
    exponents()
    primitive_and_lifts(3 if quick else 6,2 if quick else 4)
    verify_cells(3 if quick else 5)
    reconstruction(5 if quick else 7,12 if quick else 24)
    print("PASS")
