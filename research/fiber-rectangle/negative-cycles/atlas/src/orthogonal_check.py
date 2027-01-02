"""Orthogonal-row family of K_4,n. Check orbits, binary slices and densities."""
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement,product
from argparse import ArgumentParser
from pathlib import Path
from math import comb,isqrt
from circles import orbit
from k4 import counts, moments
from bipartite import inner
if not __debug__:
    raise RuntimeError("Keep assertions enabled")
HOME=Path(__file__).resolve().parents[1]


def bound(b,x):
    return 3*x*x-8*b*max(0,x-b)


def eligible(b):
    # Count all radii using congruences, without looping over the radii.
    r=0
    for x in range(2*b+1):
        lim=bound(b,x)
        if x%2:
            r+=(lim+5)//8
            continue
        u=lim//4
        odd=x%4==2
        r+=(u+int(odd))//2+int(not odd)
        if odd:
            r-=(u+1)//8
        else:
            while u>=4:
                u//=4
                r-=(u+1)//8
    return r


def full(b,raw):
    classes={}
    for x in combinations_with_replacement(range(b+1),4):
        y=tuple(b-i for i in x)
        other=tuple(reversed(y))
        key=orbit(x,y) if raw else min(x,other)
        z=counts(x,y)
        T=sum(x)
        s=sum(w*w for w in inner(x))
        assert s==4*sum(i*i for i in x)-T*T
        assert moments(x,y)==(2*s,0,3*(2*T-4*b)**2)
        assert classes.setdefault(key,z)==z
    h=Counter(classes.values())
    return len(classes),len(h),sum(w==1 for w in h.values())


def checkrows(short):
    lines=(HOME/"results"/"orthogonal.txt").read_text().splitlines()
    assert lines[0]=="n b I V unique eligible"
    for j,line in enumerate(lines[1:],2):
        n,b,I,V,U,E=map(int,line.split())
        assert j==b and n==4*b
        assert 2*I==comb(b+4,4)+comb(b//2+2,2)
        assert U<=V<=E==eligible(b) and I>=2*V-U
        if b<=(10 if short else 18):
            assert full(b,True)==(I,V,U)
        elif b<=(16 if short else 56):
            assert full(b,False)==(I,V,U)
    assert j==512
    print("Orthogonal family, all 511 arithmetic bounds; orbit check through",
          40 if short else 72,"columns; direct counts through",64 if short else 224)


def loc(p,e,m):
    if e==0:
        return Fraction(1)
    if m%p:
        return Fraction(p+(1 if pow(-m,(p-1)//2,p)==1 else -1),p)
    if e==1:
        return Fraction(1)
    t=Fraction(p*p-1,p*p)
    if m%(p*p)==0:
        t+=loc(p,e-2,m//(p*p))/p
    return t


def local(short):
    for p,E in ((3,4 if short else 5),(5,3),(7,2),(11,2),(13,2)):
        for e in range(1,E+1):
            q=p**e
            sq=Counter(i*i%q for i in range(q))
            two=Counter()
            for x in sq:
                for y in sq:
                    two[(x+y)%q]+=sq[x]*sq[y]
            tri=Counter()
            for u in two:
                for z in sq:
                    tri[(u+z)%q]+=two[u]*sq[z]
            for m in range(q):
                assert Fraction(tri[m],q*q)==loc(p,e,m)
                d=[loc(p,j,m)-loc(p,j-1,m) for j in range(1,e+1)]
                assert sum(map(abs,d))<=Fraction(1,p)
                assert all(a*a<=Fraction(1,p**i) for i,a in enumerate(d,1))
                assert d[0]==Fraction(0 if not m%p else
                    (1 if pow(-m,(p-1)//2,p)==1 else -1),p)
    for e in range(3,6 if short else 7):
        q=1<<e
        z=Counter()
        for x in product(range(q),repeat=3):
            m=sum(i*i for i in x)%q
            z[m]+=1
            if all(i%4==1 for i in x):
                z[m,1]+=1
            if all(i%4==3 for i in x):
                z[m,3]+=1
        for m in range(q):
            if m%4:
                assert Fraction(z[m],q*q)==(0 if m%8==7 else 1 if m%8==3 else Fraction(3,2))
            for j in (1,3):
                assert 8*z[m,j]==(q*q if m%8==3 else 0)
    print("Local counts and partial sums checked for p=2,3,5,7,11,13")


def edge_test(short):
    samples=[120,240,500] if short else [80,127,240,500,812,1021]
    checked=0
    for X in samples:
        H=isqrt(X)//2
        table=Counter()
        for w in range(H+1):
            for i in range(w//3+1):
                for j in range(i,(w-i)//2+1):
                    k=w-i-j
                    y=(i,j,k,X-w)
                    m=(i-k)**2-(i-k)*(j-k)+(j-k)**2
                    A=4*sum(a*a for a in y)-X*X
                    assert 3*A==9*X*X-24*X*w+16*w*w+8*m
                    assert 8*w*(X-w)<=3*X*X-A<=8*X*w
                    assert H==w or (w+1)*(X-w-1)>X*w
                    table[A]+=1
        checked+=sum(x==1 for x in table.values())
        for s in table:
            assert 3*X*X-s<=8*H*X
    print("Endpoint interval tests, unique entries",checked)


if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("--quick",action="store_true")
    arg=p.parse_args()
    checkrows(arg.quick)
    local(arg.quick)
    edge_test(arg.quick)
    print("PASS")
