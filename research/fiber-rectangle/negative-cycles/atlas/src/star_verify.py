"""Shared special vertex. Read the exact endpoint sums from star.cpp.
All pairs of sign words at q=4,8. No random numbers or floating point.
For q=4 also compare with direct inclusion-exclusion of simple cycles.
"""
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
import sys

from verify_witnesses import adjacency, cycle_vector

if not __debug__:
    raise RuntimeError("Keep assertions enabled.")
here = Path(__file__).resolve().parents[1] / 'results'


def summaries(A, B, q):
    r=q-1
    a=r-2*len(A)
    b=r-2*len(B)
    s=a+b
    w=sum(1-2*((i&j).bit_count()%2) for i in A for j in B)
    W=-r+2*(len(A)+len(B))+4*w
    U=(a*a+b*b-2*r)//2+2*s
    V=a*b
    return (U,V,W),s


def original(f,g,q):
    edges=[(i,q+j) for i in range(q) for j in range(q) if (i&j).bit_count()&1]
    edges += [(i,2*q) for i in f]+[(q+j,2*q) for j in g]
    return cycle_vector(adjacency(2*q+1,edges))


def orbit_keys(q):
    # Binary transvections and their contragredients, then interchange sides.
    gens=[]
    m=q.bit_length()-1
    for i,j in product(range(m),repeat=2):
        if i==j:
            continue
        def move(z,i,j):
            return z ^ (((z>>j)&1)<<i)
        gens.append((tuple(move(a,i,j) for a in range(q)),
                     tuple(move(a,j,i) for a in range(q))))
    images={}
    for u,v in gens:
        assert all((a&b).bit_count()%2==(u[a]&v[b]).bit_count()%2
                   for a in range(q) for b in range(q))
        for T in (u,v):
            images[T]=[sum(1<<(T[i]-1) for i in range(1,q) if w>>(i-1)&1)
                       for w in range(1<<(q-1))]
    keys={}
    for p in product(range(1<<(q-1)),repeat=2):
        if p in keys:
            continue
        todo=[p]
        while todo:
            a,b=todo.pop()
            if (a,b) in keys:
                assert keys[a,b]==p
                continue
            keys[a,b]=p
            todo.append((b,a))
            todo.extend((images[u][a],images[v][b]) for u,v in gens)
    return keys


def check(q,data):
    coefs=[]
    for t in data.splitlines():
        if not t.startswith(str(q)+" "):
            continue
        _,d,A,B,C,L,D,E=map(int,t.split())
        assert d==len(coefs)+1 and D==L-A and (B-C)%2==0
        if d<=5:
            assert D==0
        if d==6:
            assert D==-(q-4)*q*q
        coefs.append((A,(B+C)//2,(B-C)//2,2*D))
    assert len(coefs)==2*q-1
    assert coefs[:3]==[(1,0,1,0),(q-2,0,-2,0),((q-2)*(q-3),q,6-3*q,0)]
    orbits=orbit_keys(q)
    subs=[{i for i in range(1,q) if w>>(i-1)&1} for w in range(1<<(q-1))]
    summaries_for_vector={}
    vector_for_summaries={}
    by_prefix={}
    by_orbit={}
    fibers=defaultdict(set)
    one={}
    for i,j in product(range(len(subs)),repeat=2):
        F,G=subs[i],subs[j]
        triple,s=summaries(F,G,q)
        U,V,W=triple
        v=tuple(A*U+B*V+C*W+D*s for A,B,C,D in coefs)
        full=(tuple(sorted((len(F),len(G)))),W)
        assert vector_for_summaries.setdefault(full,v)==v
        assert summaries_for_vector.setdefault(v,full)==full
        assert by_prefix.setdefault(v[:6],v)==v
        assert by_orbit.setdefault(orbits[i,j],v)==v
        fibers[v].add(orbits[i,j])
        if i==0:
            assert one.setdefault(len(G),v)==v
        if q==4 and "--skip-trace" not in sys.argv:
            counts=original(F,G,q)
            if i==j==0:
                base_counts=counts
                base_v=v
            assert all(2*(x-y)==b-a for x,y,a,b in zip(counts,base_counts,v,base_v))
    assert len(set(one.values()))==q
    assert len(vector_for_summaries)==len(fibers)==len(summaries_for_vector)
    assert len(by_orbit)==sum(map(len,fibers.values()))
    single=defaultdict(set)
    for j in range(len(subs)):
        single[len(subs[j])].add(orbits[0,j])
    print('q',q,'pairs',len(orbits),'classes',len(by_orbit),'vectors',len(fibers),
          'multiplicity',dict(sorted(Counter(map(len,fibers.values())).items())))
    print('single side classes by weight',[len(single[i]) for i in range(q)])
    opt=max(fibers,key=lambda v:len(fibers[v]))
    print('maximum within the family',len(fibers[opt]),'parameters',summaries_for_vector[opt],
          'representatives as masks (bit i-1 at i)',sorted(fibers[opt]))


def first_eight():
    q=16
    A,B=set(range(1,7)),set(range(10,16))
    C,D=set(range(1,9)),set(range(1,8))|set(range(11,16))
    t,s=summaries(A,B,q)
    t2,s2=summaries(C,D,q)
    assert t==t2 and s!=s2
    print('q16 example U,V,W',t,'s',s,s2,'b8(first)-b8(second)',(q-4)*q*q*(s-s2))


if __name__=="__main__":
    text=(here/'star.txt').read_text(encoding='ascii')
    for q in [4,8]:
        check(q,text)
    first_eight()
    print("PASS", "with K9 trace" if "--skip-trace" not in sys.argv else "skipped K9 trace")
