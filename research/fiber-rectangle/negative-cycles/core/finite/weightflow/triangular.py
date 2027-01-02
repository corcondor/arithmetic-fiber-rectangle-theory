"""Depth m >= 3. Heterogeneous cuts for triangular detection."""
from math import comb, prod
from pathlib import Path
import sys
if not __debug__:
    raise RuntimeError("Enable assertions")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'rectangleperiods'))
from period import cut


def witness(m,d,D):
    r = m-1
    e = D-r*d
    assert r>=2 and 0<d<e and d%2==e%2==0
    if d<2*r:
        return d,d,e
    return 2*r,d-2,e+d-2


def literal(m,d,D,l):
    # [outer, ad_inner^(m-2) last]. Chronological cuts per the manuscript.
    r = m-1
    p,a,b = witness(m,d,D)
    t = (D-r*l,)+(l,)*r
    value = 0
    for i in range(r):
        s = (a,)*i+(b,)+(a,)*(r-1-i)
        value += (-1)**(r-1-i)*comb(r-1,i)*(cut((p,)+s,t)-cut(s+(p,),t))
    return -value


def diagonal(m,d,D):
    r = m-1
    e = D-r*d
    if d<2*r:
        return comb(e,d)-1
    b = e+d-2
    stop = r-int(d==2*r)
    return (comb(b,d)-comb(b,e))*prod(comb(d-2,2*j) for j in range(1,stop))


def check():
    n,off,mid,big = 0,0,0,0
    for m in range(3,12):
        r = m-1
        for D in range(2*m+2, min(m*(2*r+8)+4,170), 2):
            for d in range(2,(D-1)//m+1,2):
                a = literal(m,d,D,d)
                assert a==diagonal(m,d,D)>0,(m,d,D,a)
                mid += d==2*r
                big += d>2*r
                n += 1
                for l in range(d+2,(D-1)//m+1,2):
                    assert literal(m,d,D,l)==0,(m,d,D,l)
                    off += 1
                cut.cache_clear()
    print("Strictly positive diagonal:",n,"boundary",mid,"large",big)
    print("Zeros above diagonal:",off)
    for m,D in ((3,20),(3,26),(4,34)):
        L = list(range(2,(D-1)//m+1,2))
        print("m D",m,D,"labels",L)
        for d in L:
            print(witness(m,d,D),[literal(m,d,D,j) for j in L])
    print("PASS")


if __name__=="__main__":
    check()
