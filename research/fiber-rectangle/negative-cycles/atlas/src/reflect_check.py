"""Checks for the reflection contribution of K(4,n). Standard library only.

python -B src/reflect_check.py
python -B src/reflect_check.py --quick
"""
import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import factorial, isqrt, prod
from pathlib import Path
from bipartite import burnside, inverse

if not __debug__:
    raise RuntimeError("run with enabled assertions")
OUT=Path(__file__).resolve().parent.parent/"results"


def pi_interval():
    def atan(inv):
        vals=[F((-1)**k,(2*k+1)*inv**(2*k+1)) for k in range(25)]
        return sum(vals[:-1]),sum(vals)
    x,y=atan(5)
    a,b=atan(239)
    return 16*x-4*b,16*y-4*a


def cos_small(z):
    # Last retained degree 26, remainder at most 1.05^28 / 28!
    out=term=F(1)
    z2=z*z
    for j in range(1,14):
        term=-term*z2/((2*j-1)*2*j)
        out+=term
    return out


def decimals(a,b,k):
    Q=10**k
    def show(x):
        return "%d.%0*d"%(x//Q,k,x%Q)
    return show((a*Q)//1),show(-((-b*Q)//1))


def integrate(m):
    # Equal subintervals, positive seven-node Newton-Cotes rule, exact
    # through degree 7. Each ordinate u is rounded to the integer grid 1/Q.
    Q=10**20
    pi,hi=pi_interval()
    assert hi-pi<F(1,Q*1000) and hi<F(315,100)
    assert F(105,100)**28/factorial(28)<F(1,1000*Q)
    assert F(5,4)**2*F(4,1)<F(9,4)*(2-F(23,100)*F(223,100))**3
    c=(41,216,27,272,27,216,41)
    for k in range(8):
        assert sum(w*F(i,6)**k for i,w in enumerate(c))==F(840,k+1)
    grid=[0]*(6*m+1)
    for j in range(m):
        for i,w in enumerate(c):
            grid[6*j+i]+=w
    N=sum(grid)
    assert N==840*m
    pts=[]
    for i in range(6*m+1):
        z=cos_small(pi*i/(18*m))
        r=isqrt((Q*z.numerator)**2//(2*z.denominator**2+z.numerator**2))
        assert Q*33//100<r<Q*58//100
        pts.append(r)
    Q3=Q**3
    b=sum(grid[i]*(Q3//(Q+x)**2) for i,x in enumerate(pts))
    a=0
    for i,x in enumerate(pts):
        inner=sum(grid[j]*(Q3//(x+pts[j])**2) for j in range(i))
        a+=grid[i]*(2*inner+grid[i]*(Q3//(2*x)**2))
    raw=F(a-2*b*N+Q*N*N//4,Q*N*N)
    ratio=F(21,8*m)
    assert ratio<1
    err=F(50,Q)+40*ratio**8/(1-ratio)
    c0=F(factorial(7)*29*32,128*81*160*3)
    low,upper=(pi/3)**2*c0*(raw-err),(hi/3)**2*c0*(raw+err)
    print("panels",m,"nodes",len(pts),"C",*decimals(low,upper,14))
    print("twice C",*decimals(2*low,2*upper,14))
    assert F(4013,10000)<low<upper<F(4014,10000)
    return low,upper


def residue_checks():
    a=Counter()
    for t in product(range(12),repeat=3):
        if len({x%2 for x in t})>1:continue
        a[-sum(t)%4,sum(x*x for x in t)%12]+=1
    for n in range(8):
        count=0
        for (x,s),(y,t) in product(a,repeat=2):
            if (x+y-n)%4 or (s-t-3*(2*x-n))%12:continue
            count+=a[x,s]*a[y,t]
        assert F(count,12**6)==F(29,81*128)*[1,2,1,0][n%4]
        print("residue",n,count,12**6)


def small_orbit_key(x,y):
    def data(t):
        a,b,c,d=t
        v=(a+b-c-d,a-b+c-d,a-b-c+d)
        return prod(v),tuple(z*z for z in v)
    p,v=data(x)
    q,w=data(y)
    return min((sum(x),p,q,tuple(sorted(zip(v,w)))),
               (sum(y),q,p,tuple(sorted(zip(w,v)))))


def bound3(n):
    assert n%4==3
    groups=0
    for a in range(1,n//20+1,4):
        for b in range(a+4,n//20+1,4):
            for c in range(b+4,n//20+1,4):
                t=(2*a,2*b,2*c)
                for x in range(2,n-1,4):
                    if not n<=3*x<=2*n:continue
                    y=n-x
                    xx=inverse(x,t)
                    uv=[(b,c,a),(c,a,b)]
                    yy=[inverse(y,v) for v in uv]
                    assert small_orbit_key(xx,yy[0])!=small_orbit_key(xx,yy[1])
                    def evaluate(v):
                        h=x-y
                        w=[g*g-k*k-h for g,k in zip(t,v)]
                        return sum(g*g for g in t+v),prod(t),prod(v),sum(w[j-1]*w[j] for j in range(3))
                    assert evaluate(uv[0])==evaluate(uv[1])
                    groups+=1
    assert groups>0
    print("residue 3 pairs",n,groups)


def direct(n):
    # Independent of the sweep and the Burnside count. Work in a full
    # list of normalized count vectors, collapsing repeats only at the end.
    def split(k):
        for i in range(k+1):
            for j in range(k-i+1):
                for r in range(k-i-j+1):
                    yield i,j,r,k-i-j-r
    matches={}
    keys=set()
    for X in range(n+1):
        Y=n-X
        for x in split(X):
            for y in split(Y):
                a=small_orbit_key(x,y)
                keys.add(a)
                d=4*(sum(v*v for v in x)-sum(v*v for v in y))-X*X+Y*Y
                h=X-Y
                if (d-3*h)%12:continue
                k=(d-3*h)//12
                if not k or k < -min(x) or k > min(y):continue
                xx=tuple(v+k for v in x)
                yy=tuple(v-k for v in y)
                b=small_orbit_key(xx,yy)
                if a==b:continue
                assert matches.setdefault(a,b)==b
    assert all(matches[b]==a for a,b in matches.items())
    return len(keys),len(matches)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--quick",action="store_true")
    quick=parser.parse_args().quick
    residue_checks()
    bound3(211 if quick else 419)
    rows=(OUT/"reflect.txt").read_text(encoding="utf8").splitlines()
    assert rows[-1]=="PASS"
    tab={n:(a,b) for n,a,b in (map(int,r.split()) for r in rows[1:-1])}
    assert list(tab)==list(range(5,513))
    classes=burnside(4,max(tab))
    for n,(a,b) in tab.items():
        assert 0<=a<=classes[n] and a%2==0 and b>=0
        assert a==sum(tab[m][1]*((n-m+8)//8) for m in range(n,4,-4))
        assert n%4!=3 or a==b==0
    for n in range(5,10 if quick else 16):
        assert direct(n)==(classes[n],tab[n][0])
    check=0
    for row in (OUT/"split4.txt").read_text(encoding="utf8").splitlines()[1:]:
        n,I,V,M,allp,refl,keep,*_=map(int,row.split())
        assert (I,refl)==(classes[n],tab[n][0]) and refl<=keep<=allp
        check+=1
    assert check==44
    print("checked",check,"previous rows, direct through",9 if quick else 15)
    interval=integrate(24 if quick else 80)
    if not quick:
        more=integrate(320)
        assert interval[0]<more[0]<more[1]<interval[1]
        assert more[1]-more[0]<F(1,10**12)
        print("n classes reflected n*reflected/classes")
        for n in [5,6,7,8,9,12,13,14,15,40,60,61,128,129,130,131,253,254,255,256,509,510,511,512]:
            I=classes[n]
            r=tab[n][0]
            print(n,I,r,"%.10f"%(n*r/I))
    print("PASS")


if __name__=="__main__":
    main()
