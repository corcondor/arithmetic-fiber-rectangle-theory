"""Tests for the all-multiplicity problem. Only Python's standard library.
All rows counted separately, unordered simple cycles counted once.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product, permutations
from math import factorial, comb, perm, prod
import sys
if not __debug__:
    raise SystemExit("Run without -O")


def vec(r, word):
    return tuple(1-2*((word >> i) & 1) for i in range(r))


def mom(r, w):
    return r-2*w.bit_count()


def inj(rows):
    """Sum of products using distinct rows. Direct assignment by occupied sites."""
    n = len(rows[0])
    a = [0]*(1 << n)
    a[0] = 1
    for row in rows:
        for mask in range(len(a)-2, -1, -1):
            z = a[mask]
            if z:
                for j, w in enumerate(row):
                    if not (mask >> j) & 1:
                        a[mask | 1 << j] += z*w
    return a[-1]


def cycle_sum(r, order):
    # One ordered cycle of column indices. Positions are distinct.
    pairs = [v ^ order[i-1] for i, v in enumerate(order)]
    return inj(zip_rows(r, pairs))


def zip_rows(r, cols):
    return list(zip(*(vec(r, x) for x in cols)))


def signed(r, cols):
    # Numbered columns, even if the corresponding types coincide.
    t = len(cols)
    assert t >= 2
    words = Counter((cols[0],) + z for z in permutations(cols[1:]))
    z = sum(m*cycle_sum(r, w) for w, m in words.items())
    assert z % 2 == 0
    return z//2


def poly(rows, deg):
    # Counts of disjoint selections of rows. Terms above degrees deg discarded.
    f = {tuple([0]*len(deg)): 1}
    for row in rows:
        g = f.copy()
        for a, c in f.items():
            for i, s in enumerate(row):
                if a[i] < deg[i]:
                    b = a[:i]+(a[i]+1,)+a[i+1:]
                    g[b] = g.get(b, 0) + c*s
        f = g
    return f


def extraction():
    # Direct cycles with one, two and three copies of a reference type.
    # Invert the triangular count of completions and compare with direct matchings.
    n = 0
    for r in (6, 7, 8):
        for w in ((0, 1, 6, 18), (12, 42, 3, 17), (23, 15, 19, 6)):
            for i, x in enumerate(w):
                rest = w[:i]+w[i+1:]
                f = [0]*4
                for t in (1, 2, 3):
                    y = signed(r, (x,)*t+rest)//factorial(t)
                    for z in range(1,t):
                        y -= (1 << (z-1))*factorial(t-1)*comb(r-3-z,t-z)*f[z]
                    div = (1 << (t-1))*factorial(t-1)
                    assert y%div == 0
                    f[t] = y//div
                v = [vec(r, x ^ y) for y in rest]
                m = sum(prod(v[k//2][a] for k,a in enumerate(idx))
                        for idx in permutations(range(r), 6)
                        if idx[0] < idx[1] and idx[2] < idx[3] and idx[4] < idx[5])
                assert m == f[3] == poly(list(zip(*v)),(2,2,2))[2,2,2]
                n += 1
    print("direct matching extraction", n)


def pair(a, b, r):
    d = a ^ b
    if d.bit_count() & 1:
        d ^= (1 << r)-1
    return (a, b, d)


def ortho(i, j):
    a, b, d = i
    return all((((z ^ a) & d).bit_count()*2 == d.bit_count()) for z in j[:2])


def candidates(r, find=4):
    # The first pair is fixed up to translations by signs and row permutations.
    # Every projective column has a unique mask with last bit zero.
    u = 1 << (r-1)
    for s in range(2,r,2):
        i = pair(0, (1 << s)-1, r)
        pts = [x for x in range(u) if ortho(i,(x,x))]
        vertices = [j for x,y in combinations(pts,2) for j in [pair(x,y,r)]
                    if ortho(j,i)]
        graph = [set() for v in vertices]
        for x, y in combinations(range(len(vertices)),2):
            a, b = vertices[x], vertices[y]
            if ortho(a,b) and ortho(b,a):
                graph[x].add(y)
        def cliques(C,N):
            if len(C) == find:
                yield C
                return
            for l in sorted(N):
                yield from cliques(C+[vertices[l]], graph[l] & N)
        yield s, len(pts), len(vertices), cliques([i],set(range(len(vertices))))


@lru_cache(None)
def literal8(r, t):
    # Cache by row-pattern histogram, then sum 8-cycles literally.
    rows = sum(([x]*n for x,n in enumerate(t)), [])
    out = 0
    for seq in permutations((1,2,3)):
        S = (0,)+seq
        if S[1] > S[-1]:
            continue
        masks = [(1 << S[i]) ^ (1 << S[i-1]) for i in range(4)]
        for J in permutations(rows,4):
            w = (J[0]&masks[0]) ^ (J[1]&masks[1]) ^ (J[2]&masks[2]) ^ (J[3]&masks[3])
            out += (-1)**w.bit_count()
    return out


def b8(r, x, triple):
    rows = [0]*8
    for u in range(r):
        h = sum((((x^y)>>u)&1) << i for i,y in enumerate(triple))
        rows[h] += 1
    return literal8(r,tuple(rows))


def survives(r, system):
    for a,b,d in system:
        vals = [x for p in system if p[0]!=a for x in p[:2]]
        for trip in combinations(vals, 3):
            s, t = b8(r, a, trip), b8(r, b, trip)
            x,y,z = trip
            s1 = mom(r,a^x^y^z)
            t1 = mom(r,(a^d)^x^y^z)
            S = (mom(r,a^x)*mom(r,y^z)+mom(r,a^y)*mom(r,x^z)+mom(r,a^z)*mom(r,x^y))
            assert s-t == (s1-t1)*(3*(s1+t1)-2*S)
            if s != t:
                return False
    return True


def seven():
    a = b = 0
    for s, p, v, cl in candidates(7):
        n = u = 0
        for C in cl:
            assert len(set(z for i in C for z in i[:2])) == 8
            n += 1
            u += int(survives(7,C))
        print("r=7 size of first difference",s,"exterior types",p,"pairs",v,
              "systems after 4,6",n,"after 8",u)
        a += n
        b += u
    assert not b
    print("representatives with distinguished first pair", a, "cached tables", literal8.cache_info().currsize)



patterns = list(product((1,-1), repeat=3))
sigs = [tuple(v)+(v[1]*v[2],v[0]*v[2],v[0]*v[1],prod(v)) for v in patterns]


def split_table(r):
    # Weak compositions of the common part, after removing the parity classes.
    for cuts in combinations(range(r+7),7):
        b = (-1,)+cuts+(r+7,)
        yield tuple(b[i+1]-b[i]-1 for i in range(8))


def classify(r):
    # Only compare two tables having the same pair moments. Their difference
    # is forced to be a multiple of (+1,-1,-1,+1,-1,+1,+1,-1).
    # Normalize both tables so the first three correlations are positive.
    seen = [0]*4
    expected = Counter()
    for t in range(1, r//4+1):
        for h in split_table(r-4*t):
            a,b,c,x,y,z,m = (sum(u*v for u,v in zip(h,row)) for row in zip(*sigs))
            if min(a,b,c) <= 0 or x*y*z == 0:
                continue
            seen[0] += 1
            if 3*m != a*x+b*y+c*z:
                continue
            seen[1] += 1
            # Counts of six distinct rows with prescribed colors for
            # every pivot, computed directly by the polynomial expansion.
            rows = sum(([s]*u for s,u in zip(patterns,h)), [])
            W = [[(1,)+w for w in rows]+[(1,)+w for w in patterns if prod(w)==d]*t for d in (1,-1)]
            def proj(U, i, full):
                u = [tuple(w[i]*w[j] for j in range(4) if i!=j) for w in U]
                if full:
                    return {d:z for d,z in poly(u,(r,r,r)).items() if not any(n%2 for n in d) and z}
                return poly(u,(2,2,2)).get((2,2,2),0)
            passes = True
            for i,tri in enumerate((a*b*c,a*z*y,b*z*x,c*y*x)):
                diff = proj(W[0],i,False)-proj(W[1],i,False)
                assert diff == 16*t*(2*m+tri-(a*x+b*y+c*z))
                if diff:
                    passes = False
                    break
            if not passes:
                continue
            seen[2] += 1
            if not all(proj(W[0],i,True)==proj(W[1],i,True) for i in range(4)):
                continue
            seen[3] += 1
            assert h[0]==h[1]+1 and len(set(h[1:]))==1
            expected[h[1],t]+=1
    assert expected==Counter((s,t) for s in range(r//8+1) for t in range(1,r//4+1)
                             if 1+8*s+4*t == r)
    print("four types",r,"nonzero, 8, three colors, all",seen,"(s,t)",sorted(expected))


def parity_order(m):
    return [0]+[1<<i for i in range(m)]+[(1<<m)-1]


def star(q, c, idx, bit=0):
    # Actual +/- columns on q ordinary rows and c positive special rows.
    w = sum((((idx&i).bit_count()&1)^bit)<<i for i in range(q))
    return w


def relation(m, labels, E):
    terms=[]
    for mask in range(1<<len(labels)):
        if mask.bit_count()%2:
            continue
        s = 0
        for i,x in enumerate(labels):
            if (mask>>i)&1:
                s ^= x
        if s==0 and ((mask&E).bit_count()&1):
            terms.append(mask)
    return min(terms, key=int.bit_count, default=None)


def graph_case():
    # Endpoints 0,1 and three internally disjoint paths of lengths 2,2,4.
    edges=[(0,2),(2,1),(0,3),(3,1),(0,4),(4,5),(5,6),(6,1)]
    m=5
    # Omit coordinates 0 and 2, one in each part of this bipartite graph.
    labels=[sum((((1<<u)^(1<<v))>>i&1)<<j for j,i in enumerate([1,3,4,5,6])) for u,v in edges]
    cycles = []
    for b in range(1 << len(edges)):
        x, y = 0, 0
        for j, (u,v) in enumerate(edges):
            if (b >> j) & 1:
                x ^= (1 << u) ^ (1 << v)
                y ^= labels[j]
        assert (x == 0) == (y == 0 and b.bit_count()%2 == 0)
        if x == 0:
            cycles.append(b)
    assert sorted(b.bit_count() for b in cycles)==[0,4,6,6]
    for c in (1,2,3):
        cnt=Counter()
        q=1<<m
        for E in range(1 << len(labels)):
            R=relation(m,labels,E)
            cnt[0 if R is None or R.bit_count()>2*c else R.bit_count()]+=1
            if R is None:
                continue
            L=[j for j in range(len(labels)) if (R >> j)&1]
            k=len(L)//2
            # A shortest relation has no proper nonempty even subrelation.
            # Its cycle sum for a fixed order can be checked by direct DP.
            X=[star(q,c,labels[j]) for j in L]
            Y=[star(q,c,labels[j],(E >> j)&1) for j in L]
            u=cycle_sum(q+c,X)-cycle_sum(q+c,Y)
            assert u==4*perm(c,k)*(-1)**(k-1)*factorial(k-1)*q
        assert cnt[0]==(256,128,64)[c-1]
        print("theta(2,2,4)",c,"no visible difference, first 4 or 6 columns",sorted(cnt.items()))


def sharp(quick):
    for k in range(2,5 if quick else 7):
        m=2*k-2
        q=1<<m
        cols=parity_order(m)
        choices=(0,1,k-1,k,k+1) if k<=4 else (k-1,k)
        for c in sorted(set(choices)):
            X=[star(q,c,x) for x in cols]
            Y=[star(q,c,cols[0],1)]+X[1:]
            # Every ordering has equal contribution for a circuit. For k=2,3
            # compare also against the sum over all permutations of columns.
            delta=(cycle_sum(q+c,X)-cycle_sum(q+c,Y))*factorial(2*k-1)//4
            want=(-1)**(k-1)*factorial(2*k-1)*factorial(k-1)*q*perm(c,k)
            assert delta==want
            if k<=3:
                assert (signed(q+c,X)-signed(q+c,Y))==2*delta
            print("circuit r, labels, c, b(shift)-b(0)",q+c,2*k,c,delta)
    print("circuit verification complete")


def val2(n):
    assert n
    return (n & -n).bit_length()-1


def general_difference(quick):
    import random
    rng = random.Random(23612)
    trials = 0
    for k in range(2, 4 if quick else 5):
        p = 2*k-1
        plus = [(1,)+v for v in product((1,-1), repeat=p) if prod(v)==1]
        minus = [(1,)+v for v in product((1,-1), repeat=p) if prod(v)==-1]
        for s in (1,3,5,6,7,15):
            w = [tuple(rng.choice((1,-1)) for j in range(2*k)) for i in range(s)]
            X = list(zip(*(w+plus)))
            Y = list(zip(*(w+minus)))
            r = s+len(plus)
            def word(u):
                return sum((x<0)<<i for i,x in enumerate(u))
            X, Y = list(map(word,X)),list(map(word,Y))
            delta = -2*len(plus)
            cf = (-1)**(k-1)*factorial(k-1)
            def match(U, ix):
                return inj(zip_rows(r,[U[u]^U[v] for u,v in ix]))
            def all_pairs(P):
                if not P:
                    yield ()
                else:
                    for i in range(1,len(P)):
                        for t in all_pairs(P[1:i]+P[i+1:]):
                            yield ((P[0],P[i]),)+t
            vecs = []
            K = (r+1)&-(r+1)
            for F in all_pairs(tuple(range(2*k))):
                z = match(X,F)
                assert match(Y,F) == z+cf*delta
                if K>k:
                    assert val2(z)==val2(factorial(k))
                vecs.append(z)
            assert len(vecs)%2
            if K>k:
                assert 2*sum(vecs)+len(vecs)*cf*delta
                assert val2(2*sum(vecs))==1+val2(factorial(k))
            for rep in range(2 if quick else 5):
                order = list(range(2*k))
                rng.shuffle(order)
                cfPG = sum(match(X,[(order[i],order[i-1]) for i in range(a,2*k,2)])
                           for a in (0,1))
                diff = cycle_sum(r,[Y[i] for i in order])-cycle_sum(r,[X[i] for i in order])
                assert diff == cf*delta*(cfPG+cf*delta)
                trials += 1
            if k<=3:
                denom=2*len(vecs)
                assert (signed(r,Y)-signed(r,X))*denom == (factorial(2*k-1)*cf*delta
                                                         *(2*sum(vecs)+len(vecs)*cf*delta))
    print("first differing moment: ordered cycles",trials)


def brank(S):
    piv={}
    for x in S:
        while x:
            j=x.bit_length()
            if j in piv:
                x ^= piv[j]
            else:
                piv[j]=x
                break
    return len(piv)


def torus(a,b):
    # No chosen faces used. Enumerate *all* simple cycles up to b.
    n=a*b
    edges=[]
    g=[[] for i in range(n)]
    for i in range(a):
        for j in range(b):
            u=i*b+j
            for v in (((i+1)%a)*b+j, i*b+(j+1)%b):
                k=len(edges)
                edges.append((u,v))
                g[u].append((v,k))
                g[v].append((u,k))
    assert len(edges)==2*n
    C={j:set() for j in range(4,b+1,2)}
    def rec(root,u,vs,es,h):
        if h==b:
            return
        for v,k in g[u]:
            if v==root and h>=3:
                C[h+1].add(es|(1<<k))
            elif v>root and not (vs>>v)&1:
                rec(root,v,vs|(1<<v),es|(1<<k),h+1)
    for i in range(n):
        rec(i,i,1<<i,0,0)
    total=[]
    for j,Z in C.items():
        total.extend(Z)
        v=n+1-brank(total)
        assert v==(j<a)+(j<b)
        print("torus",a,b,"bound, number at length, rank, missing",j,len(Z),n+1-v,v)


def first_weight(quick):
    # Direct enumeration over selections of actual columns and orders. The
    # comparison here also includes subsets of labels which are NOT circuits.
    edges=[(0,2),(2,1),(0,3),(3,1),(0,4),(4,5),(5,6),(6,1)]
    labels=[sum((((1<<u)^(1<<v))>>i&1)<<j for j,i in enumerate([1,3,4,5,6])) for u,v in edges]
    def run(words,c,f,g,q,j,want):
        u = [star(q,c,w,(f>>i)&1) for i,w in words]
        v = [star(q,c,w,(g>>i)&1) for i,w in words]
        total = 0
        for C in combinations(range(len(words)),j):
            if not any((f^g)>>words[z][0]&1 for z in C):
                continue
            total+=signed(q+c,tuple(u[i] for i in C))-signed(q+c,tuple(v[i] for i in C))
        assert total==2*want,(total,want)
        print("fixed multiplicities: q, c, columns, length, difference",q,c,len(words),2*j,want)
    for x in (1,2):
        arr = list(enumerate(labels))+[(0,labels[0])]*(x-1)
        run(arr,3,1,4,32,4,0)
        if not quick:
            run(arr,3,1,4,32,6,46080*(1-x))
    run(list(enumerate(range(8))),2,0,1,8,4,-6*8*2*7)
    run(list(enumerate(range(8)))+[(0,0)],2,0,1,8,4,-6*8*2*7*2)
    run(list(enumerate(range(8)))+[(0,0)],1,0,1,8,4,0)

if __name__ == "__main__":
    quick="--quick" in sys.argv
    extraction()
    seven()
    for r in range(4, (9 if quick else 19)+1):
        classify(r)
    general_difference(quick)
    graph_case()
    torus(6,8)
    torus(6,6)
    first_weight(quick)
    sharp(quick)
    print("PASS")
