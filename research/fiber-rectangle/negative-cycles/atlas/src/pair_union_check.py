"""Exhaust K>0 (one nonzero pair), including overlaps between distinct K."""
from collections import Counter
from itertools import combinations_with_replacement
from argparse import ArgumentParser
from pathlib import Path
from math import comb
from circles import orbit
from k4 import counts,moments
from one_pair_check import reflected
if not __debug__:
    raise RuntimeError("Keep assertions enabled")
ROOT=Path(__file__).resolve().parents[1]


def totals(n):
    tot=rep=P=0
    for k in range(4-n%4,n+1,4):
        a,b=(n+k)//4,(n-k)//4
        tot+=(comb(a+2,2)*comb(b+2,2)+(a//2+1)*(b//2+1))//2
        P+=reflected(n,k)
        # z>K and i=j: i+L+R < b, a simplex count.
        rep+=comb(b+2,3)
        # excluded classes have l=r>=0. Count nonnegative i,j of fixed
        # parity with i+j>k/2. Equivalent to i=a-l-2p,j=b-l-2q,
        # p+q < b-l, p<=(a-l)//2, q<=(b-l)//2.
        for l in range(b+1):
            w=b-l
            ceiling_p=(a-l)//2+1
            ceiling_q=(b-l)//2+1
            f=lambda v: max(0,v)*max(1,v+1)//2
            rep+=f(w)-f(w-ceiling_p)-f(w-ceiling_q)+f(w-ceiling_p-ceiling_q)
    return tot-rep,rep,P


def compare(n):
    seen={}
    chosen=set()
    for k in range(4-n%4,n+1,4):
        a,b=(n+k)//4,(n-k)//4
        for i,j in combinations_with_replacement(range(a+1),2):
            for l,r in combinations_with_replacement(range(b+1),2):
                x=(i,j,l,r)
                y=(a-i,a-j,b-l,b-r)
                if x>(y[1],y[0],y[3],y[2]):
                    continue
                key=orbit(x,y)
                A,B,W=moments(x,y)
                w=(counts(x,y),B==0==W)
                assert seen.setdefault(key,w)==w
                if ((i+j-a!=l+r-b or k>=2*(j-i+r-l)) and
                    (j-i!=r-l or k>=2*abs((i+j-a)-(l+r-b)))):
                    assert key not in chosen
                    chosen.add(key)
    assert chosen==set(seen)
    c=Counter(seen.values())
    return (Counter(c.values()),max((m for (v,z),m in c.items() if z),default=0),
            max(m for (v,z),m in c.items() if not z))


def main(short):
    lines=(ROOT/"results"/"pair_union.txt").read_text().splitlines()
    assert lines[0]=="n I V unique max zero_max other_max redundant histogram"
    rows=set()
    for line in lines[1:]:
        t=line.split()
        n,I,V,J,M,Z,R,D=map(int,t[:8])
        assert n not in rows and n%2==0 and n>4
        rows.add(n)
        hist=Counter({int(w.split(":")[0]):int(w.split(":")[1]) for w in t[8:]})
        assert all(m>=1 and ct>0 for m,ct in hist.items())
        assert I==sum(m*ct for m,ct in hist.items()) and V==sum(hist.values())
        assert J==hist[1] and M==max(hist)==max(Z,R) and (Z==0)==(n%4==2)
        i,d,p=totals(n)
        assert (i,d)==(I,D) and I-V>=p
        if n<=(14 if short else 26):
            assert compare(n)==(hist,Z,R)
        if n in (120,122,240,242,360,362):
            print("n",n,"I",I,"V",V,"J",J,"reflected",p,"additional",I-V-p,"max",M)
    print("Union K>0. Checked",len(rows),"tables, 192-action orbits through",14 if short else 26)
    print("PASS")


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("--quick",action="store_true")
    main(ap.parse_args().quick)
