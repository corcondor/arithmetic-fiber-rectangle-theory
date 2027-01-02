"""Small exact controls for exterior flips and the finite seven-point claim.
No graph catalogue, external package or probabilistic assertion is needed.
"""
import sys
from collections import Counter
from itertools import combinations, permutations
from math import prod, factorial
from pathlib import Path
from random import Random
from ports_response import response, matchings, is_one
if not __debug__:
    raise RuntimeError("Do not disable assert")
OUT = Path(__file__).resolve().parents[1]/"results"
rng = Random(701753)
def sign():
    return rng.choice((-1,1))

def matrix(m):
    a = [[0]*m for _ in range(m)]
    for i,j in combinations(range(m),2):
        a[i][j] = a[j][i] = sign()
    return a

def cycles(A, X):
    # Enumerate actual simple cycles first. Record their exterior edge sets.
    m,t = len(A),len(X)
    ans = Counter()
    for j in range(3,m+t+1):
        for U in combinations(range(m+t),j):
            if U[0]>=m or U[-1]<m:
                continue
            for w in permutations(U[1:]):
                if w[0]>w[-1]:
                    continue
                f=1
                forest=[]
                for a,b in zip((U[0],)+w,w+(U[0],)):
                    x,y = sorted((a,b))
                    if y<m: f*=A[x][y]
                    elif x<m: f*=X[y-m][x]
                    else: forest.append((x-m,y-m))
                ans[j,tuple(sorted(forest))]+=f
    return ans

def subsets(W,b):
    for k in range(min(b,len(W))+1):
        yield from combinations(W,k)

def extract(m,t):
    A=matrix(m)
    X=[[sign() for _ in range(m)] for _ in range(t)]
    tab=cycles(A,X)
    tested=wrong=need_two=0
    for r in range(1,min(m,t//2)+1):
        for used in combinations(range(t),2*r):
            vec=[X[q] for q in used]
            remaining=[q for q in range(t) if q not in used]
            for M in matchings(tuple(range(2*r))):
                def f(h,insert):
                    i,j=M[0]
                    chain=(used[i],)+insert+(used[j],)
                    edges=[(used[k],used[l]) for k,l in M[1:]]
                    edges+= [tuple(sorted(e)) for e in zip(chain,chain[1:])]
                    return tab[2*r+h+len(insert),tuple(sorted(edges))]
                for h in range(r,m+1):
                    good=response(A,list(range(m)),M,h,vec)
                    ans=0
                    for B in subsets(remaining,(h-r)//2):
                        ans+=sum((-1)**(len(B)+len(U))*f(h,U) for U in subsets(B,len(B)))
                    assert ans==good, (m,t,M,used,h,good,ans)
                    wrong+=good!=f(h,())
                    if h-r>=4 and len(remaining)>=2:
                        s1=sum(f(h,(q,)) for q in remaining)-(len(remaining)-1)*f(h,())
                        need_two+=s1!=ans
                    tested+=1
    return (tested,wrong,need_two)

def derivative(A, vectors, h):
    # One ordered path with names assigned to k distinct edges; both orders
    # of each inserted pair are included in the symmetric matrix entry.
    x,y=vectors[:2]
    k=len(vectors)//2-1
    ans=0
    for seq in permutations(range(len(A)),h):
        edges=list(zip(seq,seq[1:]))
        for loc in permutations(range(h-1),k):
            weight=x[seq[0]]*y[seq[-1]]
            for i,(a,b) in enumerate(edges):
                if i in loc:
                    p=2+2*loc.index(i)
                    u,v=vectors[p:p+2]
                    weight*=u[a]*v[b]+u[b]*v[a]
                else: weight*=A[a][b]
            ans+=weight
    return ans

def transfer(n):
    A=matrix(n)
    count=0
    for h in range(1,n+1):
        for r in range(1,min(h,4)+1):
            v=[[rng.randrange(-3,4) for _ in range(n)] for j in range(2*r)]
            E=tuple((2*i,2*i+1) for i in range(r))
            assert response(A,list(range(n)),E,h,v)==derivative(A,v,h)
            count+=1
    return count

def projective(q):
    # Multilinear moments from the sum over all external perfect matchings.
    n=q+1
    A=matrix(n)
    vec=[[rng.randrange(-2,3) for _ in range(n)] for _ in range(2*q)]
    for r in range(1,q+1):
        total=0
        for E in matchings(tuple(range(2*r))):
            total+=response(A,list(range(n)),E,r,vec[:2*r])
        # Independent inclusion-exclusion over permutation cycles of pairs.
        v=0
        for M in matchings(tuple(range(2*r))):
            for pi in permutations(range(r)):
                u=set(range(r))
                c=1
                while u:
                    j=next(iter(u))
                    cyc=[]
                    while j in u:
                        u.remove(j)
                        cyc+=list(M[j])
                        j=pi[j]
                    c*=(-1)**(len(cyc)//2-1)*sum(prod(vec[k][a] for k in cyc) for a in range(n))
                v+=c
        assert total==2**(r-1)*factorial(r-1)*v
    return q

def bounds():
    # Coefficient losses bounded by 2^(14000 N), uniformly for N>=1.
    for s in range(1,207):
        assert 6**s*(s+1)*s**(8*s) < 2**14000
    assert 3*(2*(206*2+1)+51+103)<=3000
    assert max(2*r+h+(h-r)//2 for r in range(1,14) for h in range(r,27))==58
    assert 26+6*25+7==183
    rows=(OUT/"seven_direct.txt").read_text().splitlines()
    assert rows[0]=="graphs 522 sides 63" and len(rows)==6
    signed=(OUT/"seven_signed.txt").read_text().splitlines()
    assert len(signed)==3 and "core-orbits 522" in signed[0]
    n=0
    for h,line in enumerate(rows[1:],2):
        a=line.split()
        i,t,x,y,r=map(int,a[1::2])
        assert i==h and x+y==t and r==0
        n+=t
        if h>=4:
            assert t==0
            continue
        w=signed[h-1].split()
        assert int(w[2])==i and int(w[4])==t and int(w[6])==2*t
        assert int(w[-1])==0
    assert n==300468
    print("seven-point templates",n,"signed tests",2*n,"unresolved 0")
    print("constants and factorial bounds through support size 206 checked")

def main():
    quick="--quick" in sys.argv
    stats=[0,0,0]
    for m,t in ([(3,4),(4,4)] if quick else [(3,4),(4,4),(5,4),(4,5),(3,6)]):
        stats=[a+b for a,b in zip(stats,extract(m,t))]
    assert stats[1]>0
    if not quick:assert stats[2]>0
    print("extracted responses, contaminated before extraction, second correction needed",*stats)
    print("single-path derivatives",sum(transfer(n) for n in range(2,6 if quick else 7)))
    print("row products through degree",2*projective(3))
    bounds()
    print("PASS")

if __name__=="__main__": main()
