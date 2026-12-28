"""Checks for the two parts of the orthogonal-row boundary. Python >= 3.10."""
from pathlib import Path
from collections import Counter
from fractions import Fraction
from math import gcd,comb,prod,isqrt
from itertools import combinations_with_replacement,product
from argparse import ArgumentParser
from orthogonal_check import bound, eligible,loc
if not __debug__:
    raise RuntimeError("Keep assertions enabled")
ROOT=Path(__file__).resolve().parents[1]/"results"


def split_direct(b):
    data=[Counter(),Counter()]
    for x in combinations_with_replacement(range(b+1),4):
        X=sum(x)
        if X>2*b or (X==2*b and x>tuple(b-i for i in reversed(x))):
            continue
        s=4*sum(i*i for i in x)-X*X
        data[int(X>b)][X,s]+=1
    return [z for h in data for z in (len(h),sum(f==1 for f in h.values()))]


def tables(short):
    ref=(ROOT/"orthogonal.txt").read_text().splitlines()
    lines=(ROOT/"orthogonal_split.txt").read_text().splitlines()
    assert lines[0]==ref[0]+" V1 J1 E1 V2 J2 E2"
    e=1
    count=0
    for idx,line in enumerate(lines[1:],2):
        n,b,I,V,J,E,v,j,h,u,k,t=map(int,line.split())
        assert n==4*b and idx==b and 2*I==comb(b+4,4)+comb(b//2+2,2)
        assert v+u==V and j+k==J and h+t==E
        assert 0<=j<=v<=h and 0<=k<=u<=t
        if b<=512:
            assert line.startswith(ref[b-1]+" ")
        if b<= (13 if short else 42):
            assert split_direct(b)==[v,j,u,k]
        if not short or b<=28 or b%64==0:
            assert E==eligible(b)
        if idx==2:
            e+=1 # X=1, s=3
        # Candidate values for X=b only. Among the even X, the excluded
        # numbers have the 4^a(8k+7) shape and the prescribed parity.
        r=3*b*b
        if b%2:
            e+=(r+5)//8
        else:
            r//=4
            odd=b%4==2
            e+=(r+int(odd))//2+int(not odd)
            if not odd:
                r//=4
            while r:
                e-=(r+1)//8
                if odd:
                    break
                r//=4
        assert h==e
        if b in (16,32,64,128,256,512,1024):
            print(n, I,V,J,E, "missing",h-v,t-u,"unique",j,k,"nR",round(n*V/I,6))
        count+=1
    assert count==1023
    print("All 1023 split tables checked. Direct split through",(13 if short else 42)*4)


def fact(n):
    f={}
    for p in range(2,isqrt(n)+1):
        while n%p==0:
            f[p]=f.get(p,0)+1
            n//=p
    if n>1:
        f[n]=f.get(n,0)+1
    return f


def good(n):
    return all(p%3!=2 or not e%2 for p,e in fact(n).items())


def ram(l,a):
    ans=1
    for p,e in fact(l).items():
        q=p**e
        ans*=q*int(a%q==0)-(q//p)*int(a%(q//p)==0)
    return ans


def ppweight(p,i,u):
    # Conditional probability of an even valuation, divided by p/(p+1)
    if u%(p**i)==0:
        return Fraction(1,p) if i%2 else Fraction(1)
    j=0
    while u%p==0:
        j+=1
        u//=p
    return Fraction(p+1,p) if j%2==0 else Fraction(0)


def local(short):
    def checkmod(r):
        phi=sum(gcd(x,r)==1 for x in range(r))
        f=fact(r)
        div=[d for d in range(1,r+1) if r%d==0]
        tab={d:[ram(d,a) for a in range(d)] for d in div}
        C=lambda d,t:tab[d][t%d]
        wt=[prod(ppweight(p,e,u) for p,e in f.items()) for u in range(r)]
        sign={d:(-1)**sum(fact(d).values()) for d in div}
        for t in range(r):
            assert wt[t]==sum(Fraction(sign[d]*C(d,t),d) for d in div)
        assert sum(wt)==r
        assert sum(x*x for x in wt)==r*sum(Fraction(C(d,0),d*d) for d in div)
        h={d:[Fraction(sign[d]*sum(C(d,3*m-z*z) for z in range(d)),d*d)
              for m in range(d)] for d in div}
        for u in range(r):
            assert sum(h[d][u%d] for d in div)==sum(wt[(3*u-z*z)%r] for z in range(r))/r
        assert sum(x*x for x in h[r])==Fraction(phi,r*r)
        for d in div[:-1]:
            assert sum(v*h[d][m%d] for m,v in enumerate(h[r]))==0
        for a in [2,8]:
            inv3=pow(3,-1,r)
            mixed=sum(wt[v]*h[r][(a*v+z*z)*inv3%r] for v in range(r) for z in range(r))
            assert mixed==Fraction(phi,r)
    for r in [5,11,17,25,55]+([] if short else [85,121,125,187,275]):
        checkmod(r)
    for p in [3,5,7,11,13]:
        for m in range(1,201):
            chi=0 if m%p==0 else (1 if pow(-m,(p-1)//2,p)==1 else -1)
            a=[Fraction(1)]+[loc(p,e,m)-loc(p,e-1,m) for e in range(1,9)]
            c=[Fraction(1)]+[a[j]-Fraction(chi,p)*a[j-1] for j in range(1,9)]
            if m%(p*p):
                assert c==[1,0,Fraction(-1,p*p)]+[0]*6
            assert sum(c)>=1-Fraction(1,p*p)
    print("Local weights and mixed terms checked. Odd-prime convolution checked.")


def coordinates(short):
    count=steps=0
    for x in range(1,65 if short else 161):
        for s in range((4*x-x*x)%8+8,3*x*x+1,8):
            d,m=1,s
            while m%4==0:
                d*=2
                m//=4
            if m%8==7:
                continue
            if not s%2:
                assert d>=2
            a=8 if m%8==3 else 2
            e=next(t for t in range(24) if t%3 and (3*m-t*t-a)%(2*a)==0 and (3*x-d*t)%4==0)
            M=48//a
            for y in range(e,isqrt(3*m)+1,24):
                w=(3*x-d*y)//4
                N=(3*m-y*y)//a
                if N<=0:
                    continue
                assert N%6==1 and 0<=w<=x
                m0=N*(d*d*a//8)
                assert (4*w-3*x)**2+8*m0==3*s and m0%3==w*w%3
                assert isqrt(d*d*a//8)**2==d*d*a//8
                count+=1
                for k in (1,2,5,11):
                    yy=y+24*k
                    nn=(3*m-yy*yy)//a
                    assert nn-N==-M*k*(y+12*k) and (nn-N+M*k*(e+12*k))%(24*M*k)==0
                    assert (N-(3*(m%16)-e*e)//a)%M==0
                    assert (a*nn+yy*yy)//3==m
                    steps+=1
    print("Boundary transformation",count,"cases and",steps,"changes of y checked")


def two_sides():
    # Count possible collisions per small (A,C,D) by recovering Z.
    count=0
    for b in [200,400,1600]:
        vals=[]
        for A in range(6):
            for C in range(6):
                for D in range(C+1):
                    L=A-C-D
                    Q=A*A+L*L+C*C+D*D
                    assert 2*Q==3*A*A+3*L*L-2*A*L+(C-D)**2
                    vals.append((A,L,Q,C,D))
        for (A,L,Q,C,D),(a,l,q,c,d) in product(vals,repeat=2):
            g=L-l
            f=A-a
            if g<=0:
                continue
            Z,r=divmod(2*b*f-Q+q,2*g)
            if r or not b<=3*Z<=2*b:
                continue
            assert (2*f*(3*A-L)-3*f*f+(C-D)**2-(c-d)**2-4*b*f)%g==0
            h=(b-A,Z+L,C,D)
            t=(b-a,Z+l,c,d)
            assert sum(h)==sum(t)==b+Z and sum(x*x for x in h)==sum(x*x for x in t)
            count+=1
    assert count>0
    print("Distinct corner coincidences checked",count)


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("--quick",action="store_true")
    ap.add_argument("--skip-tables",action="store_true")
    args=ap.parse_args()
    if not args.skip_tables:
        tables(args.quick)
    local(args.quick)
    coordinates(args.quick)
    two_sides()
    print("PASS")
