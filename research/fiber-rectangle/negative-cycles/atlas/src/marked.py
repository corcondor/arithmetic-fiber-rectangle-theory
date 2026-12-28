"""Geometric and integer-power checks of the estimates for fixed flips.

Enumerate connected even families independently of F. For each such family
check all minimal covers of the faces by edges, even covers not realizable by
an odd flip on every face. Also check larger glued examples. No floats.
"""
from collections import Counter, defaultdict
from itertools import combinations, permutations
from math import comb
from cumulants import Partition, compression, geometry, valid_sets

if not __debug__:
    raise RuntimeError("Run without -O")


def check_marks(cycles, statistics, all_covers=True):
    r = len(cycles)
    f = [compression(C, 0) for C in cycles]
    D2, delta = geometry(f, 0)
    D = D2//2
    assert not D2%2
    occ = defaultdict(int)
    degree = Counter()
    for i,C in enumerate(cycles):
        degree.update(C)
        for a,b in zip(C,C[1:]+C[:1]):
            e = tuple(sorted((a,b)))
            occ[e] |= 1 << i
    assert all(U.bit_count()%2 == 0 for U in occ.values())
    zeta = sum(max(t-3,0) for t in degree.values())
    B = sum(U.bit_count()//2 for U in occ.values() if U.bit_count()>=4)
    q = D+2-r
    w = 3*D-zeta-B
    t = max(0,min(2*delta,r)-4)
    assert w+2*q+2*delta <= 6*(D-r//2+1)
    assert 2*(t-B)<=r-4
    assert q>=0 and D>=2
    by_cover = defaultdict(set)
    # Independent check of the dimension estimate on the parity kernel.
    pivot={}
    for e,U in occ.items():
        by_cover[U].add(e)
        z=U
        while z and z.bit_length() in pivot:z^=pivot[z.bit_length()]
        if z:pivot[z.bit_length()]=z
    assert r-len(pivot)<=delta+1
    choices = sorted(by_cover)
    statistics["diagrams"]+=1
    if B:
        statistics["with a repeated edge"]+=1
    if all_covers:
        def sets():
            for k in range(1,min(len(choices),r-1)+1):
                for a in combinations(choices,k):
                    m = 0
                    for b in a:
                        m |= b
                    if m != (1<<r)-1:
                        continue
                    if any(not (u & ~union(v for v in a if v!=u)) for u in a):
                        continue
                    yield a
    else:
        def sets():
            a = []
            m = 0
            for u in choices:
                if u & ~m:
                    m |= u
                    a.append(u)
            yield a

    from itertools import product
    for sub in sets():
        options = [sorted(by_cover[u]) for u in sub]
        if not all_covers:
            options = [v[:1] for v in options]
        for selected in product(*options):
            vertices = sorted({v for e in selected for v in e})
            m = len(vertices)
            conn = Partition(m)
            d = 0
            for a,b in selected:
                conn.join(vertices.index(a),vertices.index(b))
                d += int(degree[a]==degree[b]==2)
            l = conn.size()
            assert d<=l and sum(degree[v] for v in vertices)>=2*r
            assert zeta>=2*r-3*m+2*d
            A = w+2*q+t+d
            x,y = D-r+m,r//2+l-m
            assert x>=0 and 2*(x+y)>=D
            assert A<=3*D+2*q+d<=6*(x+y)+1
            assert A<=3*D+2*q-3*r//2+3*m-2<=6*x+3*y+1
            # New fourth-root estimates. Adjacent marks on a chain of
            # degree-two vertices correspond to identical face masks.
            p=sum(degree[v]==2 for v in vertices)
            assert all(sum(v in e for e in selected)==1 for v in vertices if degree[v]==2)
            internal=sum(occ[e].bit_count()==2 and min(degree[a] for a in e)>2 for e in selected)
            k=len(selected)
            assert k>=m-l
            assert sum(degree[v] for v in vertices)>=r+2*(m-l)
            assert zeta>=max(2*r,r+2*(m-l))-3*m+p
            cost=max(0,min(delta,r)-2)
            benefit=zeta+B+internal-cost
            assert benefit>=max(2*r-2*m-l,r-3*l)+d
            free=w-internal
            assert free>=0
            price=(free+q if free>=q else 2*q)+cost+d
            assert price<=4*D+2-r+d
            assert price<=4*(x+y)+1
            assert price<=4*x+2*y+1
            statistics["covers"]+=1
            if d:
                statistics["interior marks"]+=1
            if y>0:
                statistics["sparse bound required"]+=1


def union(a):
    m = 0
    for i in a:
        m |= i
    return m


def cases(n,r):
    weights = {e:1<<i for i,e in enumerate(combinations(range(n),2))}
    cycles = []
    masks = []
    for j in range(3,n+1,2):
        for S in combinations(range(n),j):
            for p in permutations(S[1:]):
                if p[0]>p[-1]:
                    continue
                c = (S[0],)+p
                cycles.append(c)
                masks.append(sum(weights[tuple(sorted(e))] for e in zip(c,c[1:]+c[:1])))
    stat = Counter()
    for indices in valid_sets(masks,r):
        labels = Partition(r)
        for i,j in combinations(range(r),2):
            if masks[indices[i]]&masks[indices[j]]:
                labels.join(i,j)
        if labels.size()==1:
            check_marks([cycles[i] for i in indices],stat)
    print("K",n,"faces",r,sorted(stat.items()),flush=True)


def bigger():
    stat = Counter()
    for r in range(4,66,2):
        # All cycles have the same edge. The two copies of each path
        # have disjoint interiors from all other paths.
        faces = [(0,1,2+3*i,3+3*i,4+3*i) for i in range(r//2) for _ in range(2)]
        check_marks(faces,stat,False)
        # Bipyramid with 2k triangular faces, sharing exactly two per edge.
        k = r//2
        if k>=3:
            check_marks([(v,2+i,2+(i+1)%k) for v in range(2) for i in range(k)],stat,False)
    print("larger families",sorted(stat.items()),flush=True)


def algebra():
    done = 0
    for r in range(2,81):
        for h in range(r,4*r+1):
            for c in range(1,r+1):
                for q in (0,1,3,4*r):
                    z = max(r,2*c)
                    D2 = 2*(q+c-2)+h
                    E = q+c+r-3
                    u = h-r+c-1
                    if z>2*E+2 or D2<=0:
                        continue
                    assert 3*E+3-z+2*q+3*u==3*D2+3-q-z<=3*D2+1
                    assert 0<=u<=D2
                    best=min(c-1,z-r)
                    assert 3*E+3-z+q+2*(h-r+best)<=2*D2+1
                    if q>0:
                        assert 2*q+r+2*(h-r+best)<=2*D2+1
                    done+=1
    print("conditional power checks",done,flush=True)


if __name__=="__main__":
    algebra()
    cases(4,4)
    cases(5,4)
    cases(5,6)
    cases(6,4)
    bigger()
    print("All checks passed.")
