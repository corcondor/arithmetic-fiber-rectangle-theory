"""Mod-41 zeta numerator, orders and the divisor obstruction."""
from pathlib import Path
import sys
BASE = Path(__file__).resolve().parent
if (BASE.parent/'sections').is_dir():
    sys.path.insert(0,str(BASE.parent/'sections'))
from regular import regular
from states import split, Quotient, certify, digits, pgcd
from powers import PERIOD
from math import gcd,lcm
from itertools import product


def order(h,d):
    A = Quotient(h,41)
    A.powers(d)
    assert A.power(d)==1
    for t in split(d):
        while d%t==0 and A.power(d//t)==1:
            d//=t
    certify(h,d,41)
    return d


def trace(h,n):
    w = []
    f = h[::-1]
    for i in range(1,n+1):
        w.append((-sum(w[j-1]*f[i-j] for j in range(1,i) if i-j < len(f))-(i*f[i] if i<len(f) else 0))%41)
    return w


def check():
    h = regular()
    t = trace(h,12)
    print('Traces', t)
    print('point counts mod 41', [(1-v)%41 for v in t])
    assert t[:3]==[34,21,18]
    assert (49-1+t[0])%41 == (1743-1+t[1])%41 == 0
    cases = [(a,b,c,d) for a,b,c,d in product(range(11),range(6),range(2),range(2))
             if (a-b-c+d)%41==0 and (a+b-c-d)%41==0]
    print('solutions before the polar residue',cases)
    assert all(a==c and b==d for a,b,c,d in cases)
    d = PERIOD[41]//41
    r = order(h,d)
    j = lcm(40,9,7)
    print('order on regular forms',r)
    print('residue period',j,'gcd',gcd(j,r),'D/R',d//r)
    assert lcm(j,r)==d and 3*r==d and gcd(j,r)==840
    print('Frobenius on geometric 41-torsion')
    for i in [1,2,3,4,5,6,7,8,9,10,15,20,25,40,41,205]:
        Q = Quotient(h,41)
        Q.powers(i)
        a = list(digits(Q.power(i),len(h)-1))
        a[0]=(a[0]-1)%41
        while a and not a[-1]:a.pop()
        g=pgcd(h,a,41)
        print(i,'fixed dimensions',len(g)-1)
        if i in (1,2,3,4):assert len(g)==1
        if i in (5,205):assert g==[25,1]
    v = [1,-23,-4,10,16]
    assert sum(v)==0 and [w%41 for w in v]==[pow(16,-j,41) for j in range(5)]
    print('one block of divisor coefficients',v,'extension jump',5)
    print('R(1)',sum(h)%41)


if __name__=='__main__':check()
