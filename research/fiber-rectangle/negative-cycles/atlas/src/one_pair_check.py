"""Independent test of the family with inner products (K,0,0)."""
from collections import Counter,defaultdict
from fractions import Fraction
from itertools import combinations_with_replacement,product
from argparse import ArgumentParser
from pathlib import Path
from math import comb,gcd
from circles import orbit,cycles
from k4 import counts,moments
if not __debug__:
    raise RuntimeError("Keep assertions enabled")
ROOT=Path(__file__).resolve().parents[1]


def brute(n,k,g,edge=False):
    a=(n+k)//4
    b=(n-k)//4
    seen={}
    orig={}
    for first in combinations_with_replacement(range(a+1),2):
        for second in combinations_with_replacement(range(b+1),2):
            x=first+second
            y=tuple(t-i for t,i in zip((a,a,b,b),x))
            l=sum(first)-a
            r=sum(second)-b
            i=first[1]-first[0]
            j=second[1]-second[0]
            z=2*(l-r)
            h=2*(l+r)
            A=(k*k+z*z)//2+4*(i*i+j*j)
            B=k*(i*i-j*j)
            W=3*h*h-2*k*z*h
            assert (A,B,W)==moments(x,y)
            f=counts(x,y)
            if edge:
                assert f==cycles(x,y)
            key=min(x,(y[1],y[0],y[3],y[2]))
            if g:
                assert orig.setdefault(orbit(x,y),key)==key
            assert seen.setdefault(key,(f,abs(z)))==(f,abs(z))
    if g:
        assert len(seen)==len(orig)
    detailed=Counter(seen.values())
    assert max(detailed.values())<=2
    h=Counter(Counter(f for f,z in seen.values()).values())
    return h,len(seen)-len(detailed),len(detailed)-sum(h.values())


def leading(k):
    assert k>=2 and not k%2
    h=Fraction(k,3)
    r=abs(h-1)/(h+1)
    rho=(3-r)/(3*(h+1))
    return 1-rho*gcd(3,k)/12


def reflected(n,k):
    # For each d>0, q>0, reverse q and choose i,j with the right
    # parity and both sets of nonnegative counts. Sum by q parity.
    a=(n+k)//4
    b=(n-k)//4
    c=3//gcd(k,3)
    val=0
    for d in range(c,a+1,c):
        A=a-(k*d//3+d)
        B=b-abs(k*d//3-d)
        if min(A,B)<1:
            break
        for j in [1,2]:
            m=(min(A,B)-j)//2+1
            u=(A-j)//2+1
            v=(B-j)//2+1
            val+=m*u*v-(u+v)*comb(m,2)+m*(m-1)*(2*m-1)//6
    return val


def allrows(short):
    lines=(ROOT/"results"/"one_pair.txt").read_text().splitlines()
    assert lines[0]=="n K I V unique max reflected other checked histogram"
    big=0
    raw=0
    brute_n=0
    last={}
    rows={}
    for line in lines[1:]:
        t=line.split()
        n,k,I,V,J,M,P,L,tested=map(int,t[:9])
        a,b=(n+k)//4,(n-k)//4
        assert (n,k) not in rows and k==2*(a-b)>0 and n==2*(a+b)
        rows[n,k]=V
        assert 2*I==comb(a+2,2)*comb(b+2,2)+(a//2+1)*(b//2+1)
        hist=Counter({int(w.split(":")[0]):int(w.split(":")[1]) for w in t[9:]})
        assert all(m>=1 and ct>0 for m,ct in hist.items())
        assert I==sum(m*ct for m,ct in hist.items()) and V==sum(hist.values())
        assert J==hist[1] and M==max(hist) and 0<=L<=tested<=I
        assert P+L==I-V and P==reflected(n,k) and 0<=I-J-2*P<=2*L
        if n<=(14 if short else 26) or (not short and n<=44 and k<10):
            g=n<=(12 if short else 22)
            assert brute(n,k,g,n==6)==(hist,P,L)
            raw+=int(g)
            brute_n+=1
        last[k]=(n, Fraction(V,I),Fraction(I-P,I))
        big+=1
    assert leading(2)==Fraction(143,150) and leading(6)==Fraction(25,27)
    assert leading(4)==Fraction(142,147)
    print("Fixed inner products (K,0,0). Checked rows",big,"by direct orbit",raw,
          "by column counts",brute_n)
    for k in [2,4,6,8,10,12,18,24]:
        n,r,r0=last[k]
        print("K",k,"n",n,"V/I %.8f"%r,"reflection %.8f"%r0,"limit",leading(k))
    print("PASS")


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("--quick",action="store_true")
    allrows(ap.parse_args().quick)
