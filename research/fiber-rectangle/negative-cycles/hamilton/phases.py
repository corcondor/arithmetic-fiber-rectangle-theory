"""Cycle phases, all switching representatives, all lengths and quantum tests.
Python >=3.10. No third-party packages or simulator required.
Undirected simple graphs. All masks are binary incidence vectors.
"""
from itertools import combinations, product
from collections import Counter
from fractions import Fraction as F
from math import comb, sqrt
import json

def cycles(n, edges):
    nbr = [set() for _ in range(n)]
    for i,j in edges:
        nbr[i].add(j)
        nbr[j].add(i)
    idx = {e:1<<k for k,e in enumerate(edges)}
    def bit(u,v): return idx[tuple(sorted([u,v]))]
    def path(p,z):
        a,b = p[0],p[-1]
        if len(p)>=3 and a in nbr[b] and p[1]<b:
            yield len(p), z|bit(b,a)
        for w in sorted(nbr[b]):
            if w>a and w not in p:
                yield from path(p+[w], z|bit(b,w))
    for a in range(n):
        yield from path([a],0)

def basis(vals):
    dic={}
    for x in vals:
        y=x
        while y:
            k=y&-y
            if k in dic: y^=dic[k]
            else:
                dic[k]=y
                break
    return list(dic.values())

def Walsh(tab):
    d=1
    while d<len(tab):
        for i in range(0,len(tab),2*d):
            for j in range(i,i+d): tab[j],tab[j+d]=tab[j]+tab[j+d],tab[j]-tab[j+d]
        d*=2
    return tab

def trial(i,g):
    n=g['n']
    edges=[tuple(map(int,x)) for x in g['edges']]
    assert all(a<b<n for a,b in edges) and len(set(edges))==len(edges)
    m=len(edges)
    cs=list(cycles(n,edges))
    hs=[c for L,c in cs if L==n]
    assert len(set(hs))==len(hs)
    default=sum(1<<edges.index(tuple(map(int,e))) for e in g['neg'])
    b=sum((default&u).bit_count()%2 for u in hs)
    h=len(hs)
    assert [h,b]==[g['h'],g['b']]
    # Pick a spanning forest by a disjoint-set sweep.
    ids=list(range(n))
    chord=[]
    for j,(u,v) in enumerate(edges):
        if ids[u]==ids[v]: chord.append(j)
        else: ids=[ids[u] if k==ids[v] else k for k in ids]
    r=len(chord)
    assert len(set(ids))==1 and r==m-n+1==g['rank']
    assert len(basis([z for _,z in cs]))==r
    def pack(z): return sum(((z>>k)&1)<<j for j,k in enumerate(chord))
    byL={}
    for L,z in cs: byL.setdefault(L,[]).append(pack(z))
    # All occurring lengths, precisely one representative for each switching class.
    for L,vs in byL.items():
        k=len(vs)
        assert len(set(vs))==k
        a=len(basis([v^vs[0] for v in vs]))
        row=[0]*(1<<r)
        for v in vs: row[v]=1
        Walsh(row)
        assert sum(abs(x)==k for x in row)==2**(r-a)
        assert sum(x*x for x in row)==k*(1<<r)
        assert 1<<a>=k
        if L==n:
            assert g['a']==a
            gs=basis([v^vs[0] for v in vs])
            assert len(basis([z^hs[0] for z in hs]))==a
            energy=Counter()
            for v,x in enumerate(row):
                e=sum((v&u).bit_count()%2 for u in gs)
                assert (e==0)==(abs(x)==k)
                energy[e]+=1
            assert all(energy[t]==(1<<(r-a))*comb(a,t) for t in range(a+1))
            # E P^t = zero-sum probability of the 2t-fold XOR convolution.
            # Multiplying a t-fold distribution by itself and summing gives that value.
            if h<=20:
                q=Counter([0])
                for t in range(1,5):
                    y=Counter()
                    for v,w in q.items():
                        for d in vs: y[v^d]+=w
                    q=y
                    assert sum(x**(2*t) for x in row)==sum(x*x for x in q.values())*(1<<r)
    if not h:
        print(i,'non-Hamiltonian','r',r)
        return
    a=g['a']
    print(i,g['name'],'p',h-b,'b',b,'a',a,'r',r,'leak',F(4*b*(h-b),h*h),
          'mono',F(1,1<<a),'frame-success',F(h,1<<a))

def explicit_prism():
    # Four rays of the triangular prism up to a common phase, represented by
    # (1,s,t)/sqrt(3). Compare the PGM success with the t-copy formula exactly.
    for t in range(1,6):
        q=Counter()
        for w in product((0,1,2),repeat=t):
            d=0
            for z in w: d^=z
            q[d]+=1
        assert sum(q.values())==3**t
        p=sum(sqrt(e/3**t) for e in q.values())**2/4
        print('prism copies',t,'xor counts',[q[i] for i in range(4)],'optimal success',round(p,9))
    for key in (0,1,2,3):
        for j in (0,1,2,3):
            assert sum((-1)**(i&(key^j)).bit_count() for i in range(4))==4*(key==j)

if __name__=='__main__':
    for i,g in enumerate(json.load(open('examples.json',encoding='utf8')),1): trial(i,g)
    explicit_prism()
    print("PASS")
