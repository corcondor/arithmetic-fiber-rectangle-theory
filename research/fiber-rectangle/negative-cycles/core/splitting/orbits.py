"""Signed orbit spaces for the thirteen-spin pair. See the proof in the note.
Original idea by Yuta Shibahara. Joint research by Yuta Shibahara and AI.
"""
import sys
from collections import Counter
from itertools import product
from math import prod
from functools import lru_cache
from pathlib import Path

if not __debug__:
    raise RuntimeError("Keep assertions enabled")
sys.path.insert(0,str(Path(__file__).resolve().parent.parent / "reversals"))
from wells import levels,table

@lru_cache(None)
def costs(p):
    return levels(table(p))

@lru_cache(None)
def action(p,key):
    cols=[c for c in product((-1,1),repeat=4) if prod(c)==p]
    r={"u":(1,0,2,3),"t":(2,3,0,1),"w":(0,2,1,3)}
    if key=="rev":
        return [8191-i for i in range(8192)]
    if key=="dup":
        assert p==1
        order=list(range(13))
        order[4],order[12]=12,4
    else:
        a=r[key]
        order=list(a)+[4+cols.index(tuple(c[i] for i in a)) for c in cols]+[12]
    assert sorted(order)==list(range(13))
    b=[0]
    for j in order:
        b+=[v+(1<<j) for v in b]
    E=costs(p)
    assert len(set(b))==8192 and all(E[i]==E[b[i]] and i==b[b[i]] for i in range(8192))
    return b

def sectors(p):
    for parity in (1,-1):
        yield (parity,0,0,1)
        if p==1:yield (parity,0,0,-1)
        for u,t in [(-1,1),(1,-1),(-1,-1)]:
            for dup in ([1,-1] if p==1 else [1]):
                yield (parity,u,t,dup)

def signed_space(p,parity,u,t,dup,extra=False):
    # (0,0) refers to invariance under the full symmetric group.
    gen={"rev":parity}
    if p==1:
        gen["dup"]=dup
    if u==0:
        gen.update(u=1,t=1,w=1)
    else:
        gen.update(u=u,t=t)
    maps=[(action(p,key),b) for key,b in gen.items()]
    ids=[-2]*8192
    signs=[0]*8192
    groups=[]
    E=costs(p)
    for i in range(8192):
        if signs[i]: continue
        signs[i]=parity if (i>>4).bit_count()>4 else 1
        G=[i]
        accept=True
        for j in G:
            for a,b in maps:
                h=a[j]
                if not signs[h]:
                    signs[h]=b*signs[j]
                    G.append(h)
                elif signs[h]!=b*signs[j]:
                    accept=False
        for j in G:
            ids[j]=len(groups) if accept else -1
        if accept:groups.append(G)
    n=len(groups)
    R=[];D=[];W=[]
    def row(i):
        d=Counter()
        for k in range(13):
            j=i^(1<<k)
            if ids[j]>=0:
                d[ids[j]]+=signs[i]*signs[j]
        return sorted((x,t) for x,t in d.items() if t)
    for i,G in enumerate(groups):
        W.append(len(G))
        D.append(E[G[0]]+38)
        R.append(row(G[0]))
        assert all(row(j)==R[i] and E[j]+38==D[i] for j in G)
    assert all(row(j)==[] for j in range(8192) if ids[j]<0)
    assert all(W[i]*a==W[j]*dict(R[j])[i] for i,L in enumerate(R) for j,a in L)
    return (R,D,W,groups,signs) if extra else (R,D,W)

def symmetric(R,D,W):
    import numpy as np
    n=len(W)
    A=np.zeros((n,n))
    for i,L in enumerate(R):
        for j,a in L:
            A[i,j]=a
    w=np.sqrt(np.array(W))
    return A*w[:,None]/w[None,:],np.array(D)
