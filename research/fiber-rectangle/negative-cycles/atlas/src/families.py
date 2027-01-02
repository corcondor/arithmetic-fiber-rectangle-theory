"""K_{4,n}: six points, three balanced families, and the complete finite exception list.

python families.py 12 166 167 --show
python families.py --range 4 255 --verify --cmd ./hull_oracle
python families.py --range 4 27 --brute
The separate continuous certificate covers n >= 256. The formula needs no oracle.
"""
from argparse import ArgumentParser
from collections import Counter
import os
from pathlib import Path

from k4 import ZERO,balanced,special,hull,counts,dot

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def regular(n):
    yield from special(n).values()
    for p,q in ((1,2),(1,3),(2,2)):
        for i in range(n+1):
            a,b=balanced(i,p),balanced(n-i,q)
            yield a,(b[0],b[3],b[2],b[1])


def exceptions(n):
    if n==5:
        yield (1,1,1,0),(1,0,0,1)
    if n==6:
        yield (3,1,1,1),ZERO
        yield (1,1,1,0),(1,0,1,1)
    if n==7:
        yield (4,1,1,1),ZERO
    if n==14:
        yield (2,2,2,1),(2,1,2,2)
    if n in range(7,18,2):
        q=n//2
        yield (q,q,1,0),ZERO
    q,s=divmod(n,3)
    if s==1 and 6<=q<=55:
        yield (q,q,q,1),ZERO
    if s==2 and 11<=q<=15:
        yield (q+1,q,q,1),ZERO
    if s==2 and 12<=q<=28 and q!=26:
        yield (q,q,q,2),ZERO


def classify(n):
    reg=list(regular(n))
    ex=list(exceptions(n))
    assert all(len(x)==len(y)==4 and sum(x+y)==n and min(x+y)>=0 for x,y in reg+ex)
    v,p=hull(n,reg+ex)
    plain={counts(*z) for z in reg}
    added={counts(*z) for z in ex}
    # Every listed exception is an actual vertex and cannot be generated
    # by the six points or any member of the three ordinary families.
    assert len(added)==len(ex) and set(v)-plain==added
    assert all(dot(z,t)<=d for t in plain|added for z,d in p)
    return v,p,ex


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('n',nargs='+',type=int)
    parser.add_argument('--range',action='store_true')
    parser.add_argument('--brute',action='store_true')
    parser.add_argument('--show',action='store_true')
    parser.add_argument('--verify',action='store_true')
    parser.add_argument('--cmd',type=Path,default=Path('hull_oracle.exe' if os.name=='nt' else 'hull_oracle'))
    args=parser.parse_args()
    if not args.range:
        ns=args.n
    else:
        assert len(args.n)==2 and args.n[0]<=args.n[1]
        ns=range(args.n[0],args.n[1]+1)
    exceptions_by_n=Counter()
    total=0
    print('columns vertices facets exceptional_vertices checked_lower_facets visited_boxes')
    for n in ns:
        assert n>=4
        pts,faces,ex=classify(n)
        if ex:
            exceptions_by_n[n]=len(ex)
        nodes=tests=0
        if args.brute:
            v,p=hull(n)
            assert faces==p and set(v)==set(pts)
        if args.verify:
            from fast_hull import planes
            assert n<=4096
            for stats,row in planes(n,faces,args.cmd.resolve()):
                assert row is None,(n,row)
                nodes+=stats[0]
                tests+=1
            assert tests==sum(z[2]>0 for z,d in faces)
            total+=tests
        print(n,len(pts),len(faces),len(ex),tests,nodes,flush=True)
        if args.show:
            for v,(x,y) in pts.items():
                print(v,'x =',x,'y =',y)
            for z,d in faces:
                print(z,'. b <=',d)
    print('PASS',len(ns),'sizes,',len(exceptions_by_n),'exceptional sizes,',
          sum(exceptions_by_n.values()),'exceptional vertices,',total,'direct lower-facet checks')
    print('exceptional sizes:',*sorted(exceptions_by_n))


if __name__=='__main__':
    main()
