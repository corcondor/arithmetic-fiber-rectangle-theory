"""Exact test for both families m = d * c * 11^h - s. Python >=3.10."""
from pathlib import Path
import os
import subprocess
from tempfile import TemporaryDirectory
from math import prod
from bisect import bisect_left, bisect_right
import sys

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'eighth'))
import bounds

A=[4801,3457,9601,1801,1117,5851,751,3001,401]
B=[9001,5281,4001,8641,241,193,7681,631,3361,2689]
P=prod(A+B)
L=14400
T=10**56


def independent(h,s,D,d):
    # Direct CRT on arbitrary-precision integers, with no scaled window.
    def side(group):
        v=[0]
        for p in group:
            q=P//p
            inv=pow(d*pow(11,h,p)*q,-1,p)
            v=[(y+q*((r+s)*inv%p))%P for r in D[p] for y in v]
        return v
    right=sorted(side(B))
    right += [x+P for x in right]
    results=[]
    for x in side(A):
        lo=(-x)%P
        results.extend(y-lo for y in right[bisect_left(right,lo):bisect_right(right,lo+T)])
    return sorted(results)


def test(exe,s,data,d=1):
    D={p:sorted(u|w|{0,p-1}) for p,(u,w) in data.items() if pow(11,L,p)==1}
    assert len(set(A+B))==19 and P>T
    extra=sorted(set(D)-set(A+B),reverse=True)
    weights={}
    rows=[f'{L} 19 9 {(T<<64)//P}']
    for p in A+B:
        weights[p]=[(r+s)*pow(d*(P//p),-1,p)%p for r in D[p]]
        rows.append(' '.join(map(str,[p,pow(11,-1,p),len(D[p])]+weights[p])))
    na,nb=[prod(len(D[p]) for p in S) for S in (A,B)]
    assert (na,nb)==(15552,18432)
    print('shift',s if d==1 else 'exceptional','period',L,'primes',len(D),'CRT assignments',na*nb*L)
    out=subprocess.check_output([exe],input='\n'.join(rows)+'\n',text=True)
    check={h:[] for h in (0,1,20,80,241,1440,7199,14399)}
    small=0
    survivors=[]
    for line in out.splitlines():
        h,i,j=map(int,line.split())
        assert 0<=h<L
        c=0
        for group,index in ((A,i),(B,j)):
            for p in group:
                index,t=divmod(index,len(D[p]))
                c+=weights[p][t]*(P//p)
            assert index==0
        c=c*pow(11,-h,P)%P
        if h in check and c<=T:
            check[h].append(c)
        if c==0 or c>T or c%11==0:
            continue
        small+=1
        if all((d*c*pow(11,h,p)-s)%p in D[p] for p in extra):
            assert all((d*c*pow(11,h,p)-s)%p in D[p] for p in A+B)
            survivors.append((h,c))
    for h,values in check.items():
        assert sorted(values)==independent(h,s,D,d)
    print('exact independent comparisons',len(check))
    print('in window',len(out.splitlines()),'positive units in range',small,
          'after additional primes',survivors)
    assert survivors==([(0,1)] if s==1 else [])


def main():
    if not __debug__:
        sys.exit('Enable assertions')
    prev=Path.cwd()
    try:
        os.chdir(here.parent/'eighth')
        data=bounds.read()
    finally:
        os.chdir(prev)
    print('P',P,'cofactor bound',T)
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'cofactor'
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',
                        here/'cofactor.cpp','-o',exe],check=True)
        for s in (0,1):
            test(exe,s,data)
        n,q,a,M=map(int,(here/'root.txt').read_text().splitlines()[-1].split()[1::2])
        assert n==512 and M==22*11**n and a==17+22*q and 0<a<M
        test(exe,-a,data,22)


if __name__=='__main__':
    main()
