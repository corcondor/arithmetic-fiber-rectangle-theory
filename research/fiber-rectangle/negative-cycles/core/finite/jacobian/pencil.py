"""Recover the regular Frobenius polynomial from scalar bracket digits.

This file is independent of the large matrix computation. It reads only
the previously certified physical recurrence and its scalar initial data.
"""
from pathlib import Path
import sys
BASE = Path(__file__).resolve().parent
if (BASE.parent/'sections').is_dir():
    sys.path.insert(0,str(BASE.parent/'sections'))
from states import divide, mul, read, scalar, det
from law import trace


P = 41
X = [0,1]


def minus_one(n):
    return [40]+[0]*(n-1)+[1]


def pencil(v,h):
    n=len(h)-1
    a=[v[i:i+n] for i in range(n)]
    b=[v[i+1:i+n+1] for i in range(n)]
    s=det(a,n,P)
    t=det(b,n,P)
    assert s*t and t==s*(-1)**n*h[0]%P
    # Each column except the last shifts. Check the final companion column.
    assert all(b[i][:-1]==a[i][1:] for i in range(n))
    assert all((b[i][-1]+sum(u*w for u,w in zip(a[i],h)))%P==0 for i in range(n))
    print('pencil size',n,'det H0',s,'det H1',t)
    return s,t


def data():
    g,m=read('phys41',P)
    h=divide(g,X,P)
    sc=scalar(h,m[1:],0,P)
    assert len(sc)==132 and divide(h,sc,P)==[17,1]
    a=[r[0]*pow(10,-1,P)%P for r in m[1:]]
    assert len(a)==133 and a[:5]==[2,0,19,36,10]
    n=len(sc)-1
    for j in range(2):
        assert sum(s*t for s,t in zip(sc,a[j:]))%P==0
    while len(a)<400:
        a.append(-sum(s*t for s,t in zip(sc,a[-n:]))%P)
    return sc,a


def check():
    f,a=data()
    b=mul(mul(minus_one(40),minus_one(9),P),minus_one(7),P)
    w=divide(b,mul(mul(minus_one(1),minus_one(1),P),[17,1],P),P)
    assert len(w)==54
    h=divide(f,w,P)
    assert len(h)==79
    print('filter W in increasing order',w)
    y=[sum(s*t for s,t in zip(w,a[i:]))%P for i in range(156)]
    pencil(a,f)
    pencil(y,h)
    print('209 scalar digits from a=2 to a=210',a[:209])
    print('first filtered digits',y[:16])
    print('numerator mod 41 in increasing order',h[::-1])
    t=trace(h,250)
    u=trace(f,250)
    assert all((s-r+sum(d for d in (40,9,7) if i%d==0)-2-pow(24,i,P))%P==0
               for i,(s,r) in enumerate(zip(t,u),1))
    z=[(1-s)%P for s in t]
    assert z[:3]==[8,21,24]
    assert all(z[i*P-1]==z[i-1] for i in range(1,251//P+1))
    print('two trace formulas matched through degree',len(z))
    for i in (1,2,3,4,5,6,9,40,41,78,205):
        print('degree',i,'point count mod 41',z[i-1])


if __name__=='__main__':
    check()
