"""Check the sharpened two-family formula of section 6.16 and the H-polynomial.
python central.py 167 --show
python central.py --range 4 255
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from math import comb

from k4 import balanced,counts,dot,hull,special
from families import exceptions,regular

if not __debug__:
    raise RuntimeError('Run with assertions enabled.')


def U(n,i):
    b=balanced(n-i,2)
    return balanced(i,2),(b[0],b[3],b[2],b[1])


def centers(n):
    if n>=15:
        yield U(n,n//2)
        if n%4==2 or n==17:
            yield U(n,n//2-1)


def short_list(n):
    yield from special(n).values()
    for q in (2,3):
        for i in range(n+1):
            b=balanced(n-i,q)
            yield balanced(i,1),(b[0],b[3],b[2],b[1])
    yield from centers(n)
    yield from exceptions(n)


def polynomial():
    # H lower envelope at alpha=1/16, beta in [-1/4,0], plus 3/100.
    p=[F(7,128)+F(3,100),-F(7,64),-F(57,32),F(15,4),1]
    cuts=[0,F(1,4),F(5,16),F(3,8),1]
    for a,b in zip(cuts,cuts[1:]):
        c=[sum(comb(j,k)*a**(j-k)*p[j] for j in range(k,5))*(b-a)**k for k in range(5)]
        bern=[sum(c[j]*F(comb(i,j),comb(4,j)) for j in range(i+1)) for i in range(5)]
        assert min(bern)>0
        print('H minimum coefficient on',a,b,min(bern))


def check(n,show=False):
    assert n>=4
    sp=list(short_list(n))
    pts,p=hull(n,sp)
    center={counts(*z) for z in centers(n)}
    full={counts(*U(n,i)) for i in range(n+1)}
    assert all(dot(g,t)<=d for t in full for g,d in p)
    base={counts(*z) for z in list(regular(n))[:-(n+1)]}
    additional={counts(*z) for z in exceptions(n)}
    assert len(additional)==len(list(exceptions(n)))
    assert len(center)==len(list(centers(n)))
    assert not additional & {counts(*z) for z in regular(n)}
    assert set(pts)-base==center|additional
    assert not (center & (base|additional))
    print(n,len(pts),len(p),len(center),len(additional),flush=True)
    if show:
        for b,(x,y) in pts.items():
            print(b,' x =',x,' y =',y)
        for g,d in p:
            print(g,'. b <=',d)


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('n',nargs='+',type=int)
    parser.add_argument('--range',action='store_true')
    parser.add_argument('--show',action='store_true')
    args=parser.parse_args()
    ns=range(args.n[0],args.n[1]+1) if args.range else args.n
    polynomial()
    print('columns vertices facets extra_U extra_exception')
    for n in ns:
        check(n,args.show)
    print('PASS',len(ns),'column counts')


if __name__=='__main__':
    main()
