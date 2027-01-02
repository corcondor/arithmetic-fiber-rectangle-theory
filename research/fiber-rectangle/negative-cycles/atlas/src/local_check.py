"""Check each short local-count tie independently by simple-path DP.

A pair of vertices in a cycle need not be adjacent.  The two definitions
are tabulated separately.  Input is the list written by local_counts.cpp.
"""
from collections import Counter,defaultdict
from itertools import combinations
from math import factorial
from pathlib import Path
from argparse import ArgumentParser
from functools import lru_cache

if not __debug__:
    raise RuntimeError("run without -O")

ROOT=Path(__file__).resolve().parents[1]/"results"


def quot(x,m):
    y,z=divmod(x,m)
    assert z==0
    return y


def edges(n,a,b):
    mat=[[1]*n for _ in range(n)]
    bit=0
    for j in range(1,n):
        for i in range(1,j):
            v=(a>>bit if j<12 else b>>i)&1
            mat[i][j]=mat[j][i]=1-2*v
            bit+=1
    return mat


@lru_cache(maxsize=None)
def subsets(n):
    return [[i for i in range(n) if mask>>i&1] for mask in range(1<<n)]


def counts(n,p):
    A=edges(n,*p)
    e=[[[0]*(n+1) for _ in A] for _ in A]
    w=[[[0]*(n+1) for _ in A] for _ in A]
    v=[[0]*(n+1) for _ in A]
    # Root all cycles at a specified vertex. Both directions are retained.
    for i in range(n):
        other=[j for j in range(n) if i!=j]
        mat=[[A[a][b] for b in other] for a in other]
        x=[A[i][j] for j in other]
        T=subsets(n-1)
        paths=[[0]*(n-1) for _ in T]
        for mask in range(1,len(T)):
            V=T[mask]
            size=len(V)+1
            if size==2:
                paths[mask][V[0]]=x[V[0]]
                continue
            z=0
            f=factorial(size-2)
            for u in V:
                h=mask^(1<<u)
                row=paths[h]
                a=mat[u]
                t=sum(row[j]*a[j] for j in T[h])
                paths[mask][u]=t
                neg=quot(f-x[u]*t,2)
                e[i][other[u]][size]+=neg
                z+=neg
            z=quot(z,2)
            v[i][size]+=z
            for u in V:
                w[i][other[u]][size]+=z
    total=[quot(sum(a[r] for a in v),r) for r in range(3,n+1)]
    for i in range(n):
        for j in range(i):
            assert e[i][j]==e[j][i] and w[i][j]==w[j][i]
            assert e[i][j][3]==w[i][j][3]
            x=e[i][j][3]
            assert w[i][j][4]==e[i][j][4]+x*(n-2-x)
        for r in range(3,n+1):
            assert sum(e[i][j][r] for j in range(n))==2*v[i][r]
            assert sum(w[i][j][r] for j in range(n))==(r-1)*v[i][r]
    def key(kind,r):
        z=[]
        for i,j in combinations(range(n),2):
            if kind=='edge':
                z.append(tuple(e[i][j][3:r+1]))
            else:
                m=5 if kind=='pair' else r+1
                xy=tuple(sorted((tuple(v[i][3:m]),tuple(v[j][3:m]))))
                z.append((xy,tuple(w[i][j][3:r+1])))
        return tuple(sorted(z))
    data={}
    for k in ('edge','pair','all'):
        data[k]=[None]*3+[key(k,r) for r in range(3,n+1)]
    return total,data


def verify(n,lines,quick):
    suffix='0_110' if n==12 else '0_143'
    targets={}
    with open(ROOT/f'collisions_{n}_{suffix}.txt') as f:
        for line_no,row in enumerate(f,1):
            if line_no in lines:
                q=row.replace("NCV ","").replace("classes ","").split()
                v=list(map(int,q[1:n-1]))
                u=[tuple(map(int,x.split(','))) if n==13 else (int(x),0) for x in q[n-1:]]
                targets[line_no]=v,u
    assert targets.keys()==lines.keys()
    report=Counter()
    for num,(pos,(w,m1,m2,kinds)) in enumerate(sorted(lines.items())):
        if quick and num>=1:break
        y,enc=targets[pos]
        assert m1 in enc and m2 in enc and m1!=m2
        assert w==(1 if y[0]*12==n*(n-1)*(n-2) else 2)
        v,a=counts(n,m1)
        z,b=counts(n,m2)
        assert v==y==z
        bound={}
        for key in a:
            begin=3 if key=='edge' else 4
            cut=next((j for j in range(begin,n+1) if a[key][j]!=b[key][j]),n+1)
            bound[key]=cut
        expected=set()
        if bound['pair']>4:expected.add(0)
        if bound['edge']>5:expected.add(5)
        if bound['pair']>5:expected.add(8)
        if bound['all']>5:expected.add(10)
        assert expected==kinds,(n,pos,bound,expected,kinds)
        for t in kinds:
            key={0:'pair',5:'edge',8:'pair',10:'all'}[t]
            report[t,bound[key]]+=w
        print(n,pos,w,'first-separation',*bound.values(),flush=True)
    print("frequencies",n,sorted(report.items()),flush=True)


def run(quick):
    rows=defaultdict(dict)
    for line in (ROOT/'local_residual.txt').read_text().splitlines():
        n,r,w,p,a,b=line.split()
        n,r,w,p=map(int,(n,r,w,p))
        A,B=[tuple(map(int,s.split(','))) for s in (a,b)]
        u,v=sorted((A,B))
        item=rows[n].setdefault(p,(w,u,v,set()))
        assert item[:3]==(w,u,v) and r not in item[3]
        item[3].add(r)
    assert set(rows)=={12,13}
    for n,d in rows.items():
        print('check',n,len(d),'stored rows',flush=True)
        verify(n,d,quick)
    print('PASS',flush=True)


if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('--quick',action='store_true')
    run(parser.parse_args().quick)
