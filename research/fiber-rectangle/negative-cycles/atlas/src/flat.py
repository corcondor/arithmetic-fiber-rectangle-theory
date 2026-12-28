"""Tests for the extra log factor in the fixed-flip probability bound.

All small odd cycle diagrams with connected overlap and even edge counts.
Check the cumulant directly, then contract a graph on the faces using
unmarked double occurrences. Test the rank bound, the exponent accounting,
a moving middle of a marked path, and the forest Fourier identity.
Python >= 3.10. No testing library. Do not run with -O.
"""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from math import pi, prod
from cmath import exp
from functools import reduce
from operator import xor
from cumulants import joint, valid_sets

if not __debug__:
    raise RuntimeError("Use Python with assertions on.")


def ncomp(edgeset):
    # Return the vertex set, a minimum spanning forest, and component count.
    parent={x:x for e in edgeset for x in e}
    def rep(i):
        while parent[i]!=i:
            i=parent[i]
        return i
    forest=set()
    for e in sorted(edgeset):
        u,v=map(rep,e)
        if u!=v:
            parent[u]=v
            forest.add(e)
    return set(parent),forest,len(parent)-len(forest)


def groups(masks,r):
    out=[1<<i for i in range(r)]
    for a in masks:
        others=[k for k in out if not (a&k)]
        others.append(sum(k for k in out if a&k))
        out=others
    return out


def covers(occ,r):
    # Any minimal cover uses at most one position on a chain. This routine
    # does not assume the cover came from a prescribed flip set F.
    representatives=defaultdict(list)
    for e,c in occ.items():
        representatives[c].append(e)
    def visit(left,selected):
        if not left:
            if all(reduce(int.__or__,(c for c in selected if c!=a),0)<(1<<r)-1
                   for a in selected):
                key=tuple(sorted(selected))
                if key not in done:
                    done.add(key)
                    yield from product(*(representatives[t] for t in key))
            return
        v=left&-left
        for cm in representatives:
            if cm&v:
                yield from visit(left&~cm,selected+[cm])
    done=set()
    yield from visit((1<<r)-1,[])


def check(n,r,exhaustive):
    edges={e:1<<i for i,e in enumerate(combinations(range(n),2))}
    cycles=[]
    masks=[]
    for j in range(3,n+1,2):
        for S in combinations(range(n),j):
            for p in permutations(S[1:]):
                if p[0]>p[-1]:
                    continue
                c=(S[0],)+p
                cycles.append(c)
                masks.append(sum(edges[tuple(sorted(e))] for e in zip(c,c[1:]+c[:1])))
    stats=Counter()
    for I in valid_sets(masks,r):
        rows=[cycles[i] for i in I]
        words=[masks[i] for i in I]
        counts=Counter(x for row in rows for x in row)
        occ=defaultdict(int)
        for i,c in enumerate(rows):
            for a,b in zip(c,c[1:]+c[:1]):
                occ[min(a,b),max(a,b)] |= 1<<i
        if len(groups(occ.values(),r))>1:
            continue
        stats['connected']+=1
        K=joint(words)
        if not K:
            stats['cancelled']+=1
        B=sum(v.bit_count()//2 for v in occ.values() if v.bit_count()>2)
        delta=sum(v.bit_count()//2-1 for v in occ.values())
        zeta=sum(max(0,v-3) for v in counts.values())
        D=sum(map(len,rows))//2-len(counts)
        q=D+2-r
        t=max(0,min(delta,r)-2)
        assert q>=0 and 2*delta<=B+zeta
        assert abs(K)<=sum(b**delta for b in range(1,r+1))
        for marks in covers(occ,r):
            V,forest,l=ncomp(marks)
            m=len(V)
            u=len(forest)
            k=len(marks)
            assert u==m-l and k<=r and k>=u
            nx=[sum(v in V for v in c) for c in rows]
            excess=sum(nx)-max(2*r,r+2*u)
            out=sum(max(0,x-3) for v,x in counts.items() if v not in V)
            outside=sum(mask.bit_count() for e,mask in occ.items()
                        if mask.bit_count()>2 and not set(e)<=V)
            assert outside<=8*out and min(nx)>=2 and excess>=0
            inside=sum(z.bit_count() for e,z in occ.items() if set(e)<=V and e not in forest)
            full=sum(a==len(c) for a,c in zip(nx,rows))
            if 2*u>=r:
                assert inside<=excess+full
            d=sum(counts[i]==2==counts[j] for i,j in marks)
            short={e for e in marks if min(counts[x] for x in e)>2 and occ[e].bit_count()==2}
            P=zeta+B+len(short)-t-d
            assert P>=max(2*r-2*m-l,r-3*l)+excess+out+k-u
            w=3*D-zeta-B-len(short)
            A=w+q+t+d
            x=D-r+m
            y=r//2+l-m
            assert x>=0 and 2*(x+y)>=D and (l>r/2 or x+y<=D) and D<=x+r
            assert l<=r/2 or A+r//2-l<=4*D+1-r//4
            assert A<=4*(x+y)+1-excess-out and A<=4*x+2*y+1-excess-out
            assert A<=4*D+2-r+d
            if not K:
                continue
            active=sorted({cm for e,cm in occ.items() if cm.bit_count()==2 and e not in short})
            # Retaining just one link per distinct mask only makes the
            # components larger if one of several parallel links is cut.
            # Here removed links are charged by the number of masks erased.
            for cut in range(len(active)+1 if exhaustive else 1):
                for discarded in combinations(active,cut):
                    comps=groups([m0 for m0 in active if m0 not in discarded],r)
                    if len(comps)>1:
                        for comp in comps:
                            sign=reduce(xor,(w for i,w in enumerate(words) if comp>>i&1))
                            assert sign and sign.bit_count()>=3
                        if 2*u<=r:
                            assert 3*len(comps)<=r+3*(excess+8*out+2*cut)
                        if 2*u>=r:
                            assert len(comps)<=excess+full+8*out+2*cut
                    stats['ranks']+=1
            stats['nonzero_covers']+=1
    print("complete",n,"faces",r,*sorted(stats.items()),flush=True)
    return stats


def forest_checks():
    # A finite torus with wraparound. Sum over two edge variables directly
    # and via the integral formula for a three-face tree.
    m=23
    t=[0 if z<3 or z>15 or z%2==0 else ((z*11+31)%17-8)/8 for z in range(m)]
    root=[exp(2j*pi*i/m) for i in range(m)]
    hats=[sum(t[j]*root[(-i*j)%m] for j in range(m)) for i in range(m)]
    for a,b,c in ((2,1,3),(1,3,5),(2,2,1),(4,2,2)):
        for U,V in [((3,4,5),(3,4,5,6)),((3,4),(4,5)),((3,),(3,4,5))]:
            h1=[sum(root[(i*z)%m] for z in U) for i in range(m)]
            h2=[sum(root[(i*z)%m] for z in V) for i in range(m)]
            value=sum(t[a+x]*t[b+x+y]*t[c+y] for x in U for y in V)
            calc=sum(hats[i]*hats[j]*hats[k]*h1[(i+j)%m]*h2[(j+k)%m]
                     *root[(a*i+b*j+c*k)%m] for i,j,k in product(range(m),repeat=3))/m**3
            assert abs(value-calc)<1e-10
    print("Tree Fourier identity checked on 12 boxes.",flush=True)


def prefixes():
    # The two outside endpoints can have many incident edges of F.
    # The length-dependent edges always have two fresh endpoints.
    n=8
    F={(0,z) for z in range(1,n)} | {(2,3),(3,5),(6,7)}
    def negatives(seq):
        return sum(tuple(sorted(e)) in F for e in zip(seq,seq[1:]))
    A=[Counter() for _ in range(3,8)]
    for P in permutations(range(2,n)):
        counts=[]
        contacts=0
        for h in range(3,8):
            path=(0,P[0])+P[2:h-1]+(P[1],1)
            counts.append(negatives(path))
            A[h-3][tuple(path)]+=1
            contacts+=negatives(path[1:-1])
        assert sum(x!=y for x,y in zip(counts,counts[1:]))<=2*contacts
    for h,c in enumerate(A,3):
        assert len(c)==prod(n-2-i for i in range(h-1))
        assert len(set(c.values()))==1
    print("Moving prefixes: uniform injections and bounded changes at all 5 lengths.",flush=True)


if __name__=='__main__':
    forest_checks()
    prefixes()
    for n,r in ((4,4),(5,4),(5,6),(6,4)):
        check(n,r,n<=5 and r<=4)
    print("All finite checks passed.",flush=True)
