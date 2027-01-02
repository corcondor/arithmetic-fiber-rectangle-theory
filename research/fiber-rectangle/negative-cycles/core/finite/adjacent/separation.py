"""Exact small initial values for separation and the high-offset identity."""
from pathlib import Path
from math import prod, factorial
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'equalmark'))
from weighted3 import tower
from zoom import shifted

if not __debug__:
    raise RuntimeError("Assertions required.")


def check_seed():
    # deg_c g_4 <= 13 by the bracket/derivative count.
    for c in range(14):
        data=[list(tower(4,c,b))[-1][1] for b in range(4)]
        u=shifted(data)
        assert u[3]==0 and u[2]==6*(c-1)**2*(c+1)*(c+2)*(c+4)**2*(c*c+3*c+6)
    print("M4 PASS")


def val(x):
    assert x
    d=0
    while x%7==0:
        x//=7
        d+=1
    return d


def check_edges():
    a=[0]+[s for s,_ in tower(106,2,0)]
    left=[0,32,7,43,2,3,20]
    right=[25,19,36,25,28,30,41]
    for n in range(1,16):
        m=7*n
        k,r=divmod(n,7)
        t=(-1)**(n+k)*factorial(r)
        am=-t*left[r]*(2*r)**k%7
        ap=2*t*right[r]*6**k%7
        assert (a[m-1]-7**n*am)%7**(n+1)==0
        assert (a[m+1]-7**n*ap)%7**(n+1)==0
        assert (am==0)==(r in (0,2)) and (ap==0)==(r==4)
        f=[(2*i*i+1)*a[i]-a[i+1]//(i+2) for i in (m-1,m)]
        assert all(a[i+1]%(i+2)==0 for i in (m-1,m))
        if n>=7:
            assert min(map(val,f))==n
        print(n,am,ap,tuple(map(val,a[m-1:m+2])),tuple(map(val,f)))
    print("PASS")


if __name__=="__main__":
    check_seed()
    check_edges()
