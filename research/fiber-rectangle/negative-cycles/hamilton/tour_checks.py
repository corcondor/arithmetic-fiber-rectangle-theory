"""Python 3.10+ standard library, no generated inputs.
Checks for Frequency. Exponential statements are proved in the paper.
"""
from fractions import Fraction as F
from itertools import combinations, permutations
from math import comb
from collections import Counter

def edge(a,b):
    return (min(a,b),max(a,b))

def basis(vals):
    t={}
    for x in vals:
        while x:
            k=x&-x
            if k in t:x^=t[k]
            else:t[k]=x;break
    return list(t.values())

def tours(n,E):
    E=sorted({edge(*z) for z in E})
    nbr=[[] for _ in range(n)]
    for k,(i,j) in enumerate(E):
        nbr[i].append((j,1<<k))
        nbr[j].append((i,1<<k))
    def path(p,y):
        for b,e in nbr[p[-1]]:
            if b==0 and len(p)==n and p[1]<p[-1]:
                yield y|e
            if b not in p:yield from path(p+[b],y|e)
    return list(path([0],0))

def endpoints():
    for k in range(2,6):
        L=[]
        for i in range(k):
            a=4*i
            L.extend((p,q) for p,q in combinations(range(a,a+4),2) if (p,q)!=(a,a+1))
            L.append((a+1,(a+4)%(4*k)))
        T=tours(4*k,L)
        a=len(basis([v^T[0] for v in T]))
        assert a==k and len(T)==1<<k
        h=len(T)
        W=[(i,(i+1)%h) for i in range(h)]+[(i,h) for i in range(h)]
        U=tours(h+1,W)
        b=len(basis([v^U[0] for v in U]))
        assert len(U)==h and b==h-1
        print("same h",h,"affine ranks",a,b,"mono",F(1,2**a),F(1,2**b))

def reconnections():
    for n in range(8,21):
        cycle={edge(i,(i+1)%n) for i in range(n)}
        for i,k,j,l in combinations(range(n-1),4):
            if min(k-i,j-k,l-j)<2:continue
            removed={edge(p,p+1) for p in [i,k,j,l]}
            for c,d in [(j,l),(l,j)]:
                new={edge(i,c),edge(k+1,c+1),edge(k,d),edge(i+1,d+1)}
                assert not (new&cycle)
                T=(cycle-removed)|new
                assert len(T)==n and len(tours(n,T))==1
    print("both four-cut reconnections on 8..20 vertices: PASS")
    for n in range(4,80):
        cycle={edge(i,(i+1)%n) for i in range(n)}
        counts=Counter()
        for i,k in combinations(range(n),2):
            if k-i in (1,n-1):continue
            counts.update([edge(i,k),edge((i+1)%n,(k+1)%n)])
        assert len(counts)==n*(n-3)//2 and set(counts.values())=={2}
        for a in range(1,1+n//2):
            used=set()
            for z in range(0,n-2*a+1,2*a):
                s=n-z-2*a
                arr=[]
                for sh in (0,1):
                    for i in range(z,z+2*a,2):
                        for j in range(z+2*a+sh,n-1,2):
                            arr.extend([(i,j),(i+1,j+1)])
                assert len(arr)==2*a*max(0,s-1)
                assert len(set(arr))==len(arr)
                assert not (set(arr)&(cycle|used))
                used.update(arr)
            assert comb(n,2)-len(used)<=3*n*a
    print("two-cut multiplicities and disjoint array coverage on 4..79 vertices: PASS")

def smallhosts():
    for n in range(3,7):
        N=comb(n,2)
        E=list(combinations(range(n),2))
        T=tours(n,E)
        out=[[0]*3 for _ in range(6)]
        for mask in range(1<<N):
            V=[u for u in T if (u&mask)==u]
            if not V: continue
            m=mask.bit_count()
            dim=m-n+1
            rank=len(basis([v^V[0] for v in V]))
            assert (1<<rank)>=len(V) and rank<=len(V)-1
            # A connected host is bipartite if and only if there is a
            # two-coloring with every present edge bichromatic.
            bip=any(all(((u>>i)^(u>>j))&1 for k,(i,j) in enumerate(E) if mask>>k&1) for u in range(1<<(n-1)))
            for q,exc in enumerate((0,1,1 if bip else 2)):
                for k,w in enumerate((1,1<<(N-m))):
                    rec=out[3*k+q]
                    rec[0]+=w*((1<<dim)-exc)
                    rec[1]+=w*((1<<(dim-rank))-exc)
                    rec[2]+=1
        print("n",n,"Hamiltonian hosts",out[0][2],"conditional mono (all/unbalanced/neither) for both laws",*[str(F(b,a)) if a else '-' for a,b,_ in out])
if __name__=='__main__':
    endpoints()
    reconnections()
    smallhosts()
    print("PASS")
