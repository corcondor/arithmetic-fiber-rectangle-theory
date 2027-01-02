"""Exact candidate generation plus a dynamic certificate for K_{4,n}.

Run from the directory containing the compiled hull_oracle executable.
Small input can be cross-checked against k4.hull(n) with --brute.
"""
import argparse
from math import gcd
from pathlib import Path
import os
import subprocess
from k4 import hull,special,balanced,moments,counts,dot

if not __debug__:
    raise RuntimeError("Keep assertions enabled.")


def pool(n):
    yield from special(n).values()
    if n%2:
        yield ((n//2,n//2,1,0),(0,0,0,0))
    q,r=divmod(n,3)
    if q>=r:
        yield ((q,q,q,r),(0,0,0,0))
    for i in range(n+1):
        for p,q in ((1,2),(1,3),(2,2)):
            t,u=balanced(i,p),balanced(n-i,q)
            yield t,(u[0],u[3],u[2],u[1])


def face(n,normal,offset):
    p,q,r=normal
    a=p-4*q+10*r
    b=4*q-12*r
    c=r
    d=3*n*n*p+4*(n**3-3*n*n)*q+(3*n*(n-1)*(n-2)*(n-3)+18*n)*r-2*offset
    f=gcd(a,b,c,d)
    return a//f,b//f,c//f,d//f


def unrank(n,row):
    a,b,c,d,e,f,i=map(int,row)
    j,s=divmod(n-a-2*b-3*c-d-2*e-3*f,4)
    assert s==0 and 0<=i<=j
    j-=i
    return (a+b+c+i,b+c+i,c+i,i),(d+e+f+j,j,f+j,e+f+j)


def planes(n,planes,cmd):
    sp=special(n)
    P=moments(*sp["P"])[:2]
    T=moments(*sp["T"])[:2]
    lowers=[p for p in planes if p[0][2]>0]
    if cmd is None:
        from plane_check import check
        for z,d in lowers:
            stats,row=check(n,face(n,z,d),P,T)
            if row is not None:
                pair=unrank(n,row)
                assert dot(z,counts(*pair))>d
            else:
                pair=None
            yield stats,pair
        return
    text=''.join(' '.join(map(str,(n,*face(n,*p),*P,*T)))+'\n' for p in lowers)
    result=subprocess.run([cmd],input=text,text=True,stdout=subprocess.PIPE,check=True,
        creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0))
    rows=result.stdout.splitlines()
    assert len(rows)==len(lowers)
    for (z,d),s in zip(lowers,rows):
        args=s.split()
        assert args[0] in ('PASS','MISS')
        missing=None
        if args[0]=='MISS':
            missing=unrank(n,args[9:])
            assert dot(z,counts(*missing))>d
        yield list(map(int,args[1:9])),missing


def verified(n,cmd,verbose=False):
    assert 4<=n and (cmd is None or n<=4096)
    candidates=list(pool(n))
    extra=[]
    log=[]
    while True:
        V,P=hull(n,candidates+extra)
        delta=set()
        for row,missing in planes(n,P,cmd):
            log.append(row)
            if missing is not None:
                delta.add(missing)
        if not delta:
            break
        assert not set(extra)&delta
        extra+=sorted(delta)
        if verbose:print("new points",n,sorted(delta),flush=True)
    return V,P,extra,log


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("n",nargs="+",type=int)
    p.add_argument("--range",action="store_true",help="two arguments are inclusive endpoints")
    p.add_argument("--cmd",type=Path,default=Path("hull_oracle"+(".exe" if os.name=="nt" else "")))
    p.add_argument("--brute",action="store_true")
    p.add_argument("--python",action="store_true",help="arbitrary precision reference oracle")
    p.add_argument("--verbose",action="store_true")
    p.add_argument("--show",action="store_true")
    args=p.parse_args()
    ns=range(args.n[0],args.n[1]+1) if args.range else args.n
    print("n VERTICES FACETS added tests nodes maxdepth leaves balances bounds excluded caps corners")
    for n in ns:
        V,P,extra,stats=verified(n,None if args.python or n>4096 else args.cmd.resolve(),args.verbose)
        if args.brute:
            A,B=hull(n)
            assert set(A)==set(V) and B==P
        print(n,len(V),len(P),len(extra),len(stats),
              *(max(v) if j==1 else sum(v) for j,v in enumerate(zip(*stats))),flush=True)
        if args.show:
            for v,pair in V.items():
                print(v,pair)
            for z,d in P:print(z,". b <=",d)


if __name__=="__main__":
    main()
