"""Independent deletion counts for boundary witnesses in card_prefix and cards.
Use bit masks of negative edges in increasing order of the larger endpoint.
"""
from collections import Counter
from itertools import combinations,permutations
from math import factorial,perm
from pathlib import Path
import sys
if not __debug__:
    raise RuntimeError('run without -O')
OUT=Path(__file__).resolve().parents[1]/"results"


def make(n,g,a,b):
    s=[[1]*n for _ in range(n)]
    for j in range(2,n):
        r=b if j==n-1 else (a if j==12 else g>>((j-1)*(j-2)//2)<<1)
        for i in range(1,j):
            if r>>i&1:
                s[j][i]=s[i][j]=-1
    return s


def signed(mat):
    # Each cycle has its least vertex fixed. Both orientations are counted.
    n=len(mat)
    z=[0]*(n+1)
    for start in range(n-2):
        b=n-1-start
        table=[[0]*b for _ in range(1<<b)]
        for mask in range(1,1<<b):
            L=1+mask.bit_count()
            ids=[i for i in range(b) if mask>>i&1]
            for v in ids:
                y=v+start+1
                if L==2:
                    table[mask][v]=mat[start][y]
                else:
                    a=table[mask^(1<<v)]
                    x=sum(a[w]*mat[y][w+start+1] for w in ids if w!=v)
                    table[mask][v]=x
                    z[L]+=x*mat[y][start]
    out=[]
    for j in range(3,n+1):
        x,r=divmod(perm(n,j)//j-z[j],4)
        assert r==0
        out.append(x)
    return tuple(out)


def calculate(n,code):
    m=make(n,*code)
    whole=signed(m)
    deck=sorted(signed([r[:i]+r[i+1:] for r in m[:i]+m[i+1:]]) for i in range(n))
    for h in range(3,n):
        assert sum(v[h-3] for v in deck)==(n-h)*whole[h-3]
    return m,whole,deck


def verify(n,k,x,y,printdeck=False):
    X,a,l=calculate(n,x)
    Y,b,r=calculate(n,y)
    h=next((j for j in range(3,n) if [i[j-3] for i in l]!=[i[j-3] for i in r]),n)
    assert h==k
    assert a[:k-3]==b[:k-3]
    print("order",n,"first difference",k,"NCVs",a,b)
    print("codes",x,y)
    print("signed row masks",*[tuple(sum((t<0)<<i for i,t in enumerate(row)) for row in M) for M in (X,Y)])
    if printdeck:
        for j,(u,v) in enumerate(zip(l,r)):
            print(j,u[:k-3],u[k-3],v[k-3])
    return a,b


def main(quick):
    verify(12,9,(19947345527871,0,1544),(30990922845247,0,1848),True)
    for n in ([13] if quick else [12,13,14]):
        v=(OUT/f"cards{n}.txt").read_text().splitlines()
        r=max((list(map(int,s.split()[1:])) for s in v if s.startswith("example ")))
        k,N,pos,*code=r
        assert n==N
        verify(N,k,code[:3],code[3:])
    print("PASS")


if __name__=="__main__":
    main("--quick" in sys.argv)
