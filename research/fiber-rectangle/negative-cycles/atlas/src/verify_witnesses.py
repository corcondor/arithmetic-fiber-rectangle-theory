"""Independent proof of the explicit lower bounds for K_12, K_13 and other small orders.

No C++ code, no enumeration data, no numerical linear algebra. Inclusion-exclusion
on vertex sets turns traces of powers into signed counts of simple cycles.
Requires only results/witnesses.json. Usage: python verify_witnesses.py [--all]
"""
from itertools import combinations
from math import comb, perm
from pathlib import Path
import json
import sys
if not __debug__:
    raise RuntimeError("Run without -O")


def adjacency(n,negative):
    A=[[1]*n for _ in range(n)]
    for i in range(n):
        A[i][i]=0
    for i,j in negative:
        assert 0<=i<j<n and A[i][j]==1
        A[i][j]=A[j][i]=-1
    return A


def traces(A,S):
    # Row i of M^k is encoded as sum_j (M^k)[i,j] B^j for M=A[S].
    # With B/2 > n^n no entry at k<=n overflows a centred digit.
    # Applying M on the left uses only signed sums of whole encoded rows.
    n=len(A)
    w=(n**n).bit_length()+2
    half=1<<(w-1)
    mask=2*half-1
    rows=[1<<(w*i) for i in range(len(S))]
    offset=half*sum(rows)
    signs=[[A[i][j] for j in S] for i in S]
    for k in range(1,n+1):
        rows=[sum(x*s for x,s in zip(rows,r)) for r in signs]
        if k>=max(len(S),3):
            tr=sum((((v+offset)>>(w*i))&mask)-half for i,v in enumerate(rows))
            yield k,tr


def cycle_vector(A):
    n=len(A)
    signed=[0]*(n+1)
    for s in range(2,n+1):
        for S in combinations(range(n),s):
            for k,tr in traces(A,S):
                signed[k]+=(-1)**(k-s)*comb(n-s,k-s)*tr
    vec=[]
    for k in range(3,n+1):
        b,r=divmod(perm(n,k)-signed[k],4*k)
        assert r==0 and 0<=b<=perm(n,k)//(2*k)
        vec.append(b)
    return vec


def invariant(A):
    n=len(A)
    edge=[[0]*n for _ in range(n)]
    for i,j,k in combinations(range(n),3):
        if A[i][j]*A[i][k]*A[j][k]<0:
            for u,v in ((i,j),(i,k),(j,k)):
                edge[u][v]+=1
                edge[v][u]+=1
    vertex=sorted(sum(e)//2 for e in edge)
    uncovered=sum(e.count(0)-1 for e in edge)//2
    strong=tuple(sorted(tuple(sorted(e)) for e in edge))
    return vertex,uncovered,strong


def main():
    data=Path(__file__).resolve().parents[1]/"results"/"witnesses.json"
    records=json.loads(data.read_text(encoding="utf-8"))
    for rec in (records if "--all" in sys.argv else records[:2]):
        n=rec["n"]
        seen=set()
        print("K",n,"target",rec["ncv"],flush=True)
        for i,e in enumerate(rec["negative_edges"]):
            A=adjacency(n,e)
            vec=cycle_vector(A)
            h,z,key=invariant(A)
            assert vec==rec["ncv"] and key not in seen
            assert sum(h)==3*vec[0]
            seen.add(key)
            print(i+1,"OK  uncovered",z,"triangle degrees",*h,flush=True)
        print("distinct switching classes >=",len(seen),flush=True)


if __name__=="__main__":
    main()
