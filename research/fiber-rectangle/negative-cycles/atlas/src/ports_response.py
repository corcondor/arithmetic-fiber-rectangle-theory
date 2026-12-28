"""Independent exact checks for Sections 28A--V.

Each cycle is generated without using any matching formula.  For the
rank-two test the Boolean transform evaluates ALL signings at once.
No probability claim about large order is inferred from a finite test.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, factorial, prod
from random import Random
import sys
from ports import profile, signs

if not __debug__:
    raise RuntimeError("Run without -O")

def matchings(a):
    if not a:
        yield ()
        return
    x = a[0]
    for j, y in enumerate(a[1:], 1):
        for m in matchings(a[1:j] + a[j+1:]):
            yield ((x,y),) + m


def is_one(E,M):
    chain = {}
    for a,b in E:
        chain[a] = b
        chain[b] = a
    y = {}
    for a,b in M:
        y[a] = b
        y[b] = a
    x = 0
    for i in range(1,len(E)+1):
        x = chain[y[x]]
        if x == 0:
            return i == len(E)
    return False


def redred(M):
    return sum(y < len(M) for x,y in M)


def entry(r,l,j):
    v = 0
    for u in range(l+1):
        c = prod(2*b-1 for b in range(u))
        t = factorial(r-2*u)//(factorial(r-2*l)*2**(l-u)*factorial(l-u))
        v += comb(j,u)*c*t
    return 2**(r-l-1)*factorial(r-l-1)*v


def matrix_check(limit):
    count = 0
    for r in range(1,limit+1):
        # One representative of each orbit under permutations of red and blue.
        R = range(r//2+1)
        reps = {}
        for m in matchings(tuple(range(2*r))):
            reps.setdefault(redred(m),m)
            if len(reps)==len(R):
                break
        raw = [[0 for j in R] for i in R]
        for E in matchings(tuple(range(2*r))):
            e = redred(E)
            for j,m in reps.items():
                raw[e][j] += is_one(E,m)
                count += 1
        z = [[Fraction(sum(comb(e,l)*raw[e][j] for e in R)) for j in R] for l in R]
        assert z == [[entry(r,l,j) for j in R] for l in R]
        for i in R:
            assert z[i][i]
            for k in range(i+1,len(R)):
                a = z[k][i]/z[i][i]
                for j in R:
                    z[k][j] -= a*z[i][j]
            assert z[i][i] == 2**(r-i-1)*factorial(r-i-1)*prod(2*b-1 for b in range(i))
    print("matching pairs tested through r =",limit,":",count)


def cuts(h,r):
    for u in combinations(range(1,h),r-1):
        yield (0,)+u+(h,)


def linear(A,col,M,h,vec):
    """F_{M,h} with explicit labelled, oriented paths."""
    val = 0
    for p in permutations(range(len(col)),h):
        for d in cuts(h,len(M)):
            f = 1
            for k,(u,v) in enumerate(M):
                seq = p[d[k]:d[k+1]]
                f *= vec[u][col[seq[0]]]*vec[v][col[seq[-1]]]
                f *= prod(A[i][j] for i,j in zip(seq,seq[1:]))
            val += f
    return val


def response(A,col,E,h,vec):
    return sum(linear(A,col,M,h,vec)
               for M in matchings(tuple(range(2*len(E)))) if is_one(E,M))


def rspecial(A,col,a,b):
    """Term-by-term comparison with an independent set-partition recurrence."""
    q = len(a)
    pairs = list(combinations_with_replacement(range(q),2))
    T = [(a[i]*b[j]+a[j]*b[i])*(1 if i==j else 2) for i,j in pairs]
    z = Counter()
    for key,k in profile(A,col).items():
        h = key[0]
        z[h,sum(key[1:])] += k*prod(x**v for x,v in zip(T,key[1:]))
    n = len(col)
    for r in range(1,n+1):
        # Permuting the r blue labels gives r! identical values.
        M = tuple((k,r+k) for k in range(r))
        for h in range(r,n+1):
            v = factorial(r)*linear(A,col,M,h,[a]*r+[b]*r)
            assert v*2**r == z[h,r]*factorial(r)**2


def outside_test(A,col,t,xi):
    """Fourier coefficients in exterior edges, including one-vertex runs."""
    m = len(col)
    n = m+t
    cross = Counter()
    for j in range(3,n+1):
        for w in combinations(range(n),j):
            h = sum(v<m for v in w)
            if not h or h==j:
                continue
            for p in permutations(w[1:]):
                if p[0]>p[-1]:
                    continue
                f = 1
                Y = []
                for a,b in zip((w[0],)+p,p+(w[0],)):
                    i,k = sorted((a,b))
                    if k<m:
                        f *= A[i][k]
                    elif i<m:
                        f *= xi[k-m][col[i]]
                    else:
                        Y.append((i-m,k-m))
                cross[j,tuple(sorted(Y))] += f
    # Generate each exterior system from its set of edges and its chosen isolated vertices.
    coeff = Counter()
    edges = list(combinations(range(t),2))
    for mask in range(1<<len(edges)):
        Y = tuple(e for l,e in enumerate(edges) if mask>>l&1)
        adj = defaultdict(list)
        for x,y in Y:
            adj[x].append(y)
            adj[y].append(x)
        if any(len(v)>2 for v in adj.values()):
            continue
        rem = set(adj)
        paths = []
        for i in range(t):
            if i not in rem or len(adj[i])!=1:
                continue
            k = i
            while True:
                rem.remove(k)
                nex = [x for x in adj[k] if x in rem]
                if not nex:
                    break
                k = nex[0]
            paths.append((i,k))
        if rem:
            continue
        unused = [x for x in range(t) if x not in adj]
        for s in range(len(unused)+1):
            for single in combinations(unused,s):
                r = len(paths)+s
                if not r or r>m:
                    continue
                E = tuple((2*i,2*i+1) for i in range(r))
                vec = [xi[k] for p in paths+[(x,x) for x in single] for k in p]
                for h in range(r,m+1):
                    j = h+len(adj)+s
                    if j<3:
                        continue
                    u = response(A,col,E,h,vec)
                    assert u%2**s==0
                    coeff[j,Y] += u//2**s
    assert all(cross[k]==coeff[k] for k in set(cross)|set(coeff))
    return len(cross)


def functions(reps):
    rand = Random(75311)
    total = 0
    for k in range(reps):
        m = 3+k%2
        t = 4
        q = 1+(k//2)%m
        col = [j%q for j in range(m)]
        A = signs(m,{e for e in combinations(range(m),2) if rand.getrandbits(1)})
        vec = lambda: [rand.choice([-1,1]) for _ in range(q)]
        total += outside_test(A,col,t,[vec() for _ in range(t)])
        rspecial(A,col,[1+3*i for i in range(q)],[5-i for i in range(q)])
    print("ordinary exterior cycle coefficients, independent checks",total)

def forest_weight(edge_list,h):
    """Product over nonempty paths, or zero if this is not a linear forest."""
    adj = defaultdict(list)
    for a,b in edge_list:
        adj[a].append(b)
        adj[b].append(a)
    if any(len(w)>2 for w in adj.values()):
        return 0
    rem = set(adj)
    weight = 1
    for i in adj:
        if i not in rem or len(adj[i])!=1:
            continue
        k = i
        while True:
            rem.remove(k)
            nex = [x for x in adj[k] if x in rem]
            if not nex:
                break
            k = nex[0]
        weight *= 2*(h[i][0]*h[k][0]+h[i][1]*h[k][1])
    if rem:
        return 0
    return weight


def all_pairs(cell_sizes):
    """One exact integer evaluation of Q(z,T) for each coloured graph."""
    col = [a for a,u in enumerate(cell_sizes) for _ in range(u)]
    n = len(col)
    pairs = list(combinations(range(n),2))
    r = Random(737351)
    vec = [(r.randrange(-2**31,2**31),r.randrange(1,2**31)) for _ in cell_sizes]
    h = [vec[i] for i in col]
    z = 68717317
    poly = []
    for B in range(1<<len(pairs)):
        ed = [e for b,e in enumerate(pairs) if B>>b&1]
        w = forest_weight(ed,h)
        if w:
            hit = set(a for e in ed for a in e)
            w *= z**len(hit)*prod(1+z*(x*x+y*y) for i,(x,y) in enumerate(h) if i not in hit)
        poly.append(w)
    for b in range(len(pairs)):
        step = 1<<b
        for i in range(0,len(poly),2*step):
            for j in range(i,i+step):
                a,c = poly[j],poly[j+step]
                poly[j],poly[j+step] = a+c,a-c
    # Exact representatives, computed independently by vertex permutations.
    reps = set(range(len(poly)))
    pidx = {e:b for b,e in enumerate(pairs)}
    for perm in permutations(range(n)):
        if any(col[i]!=col[j] for i,j in enumerate(perm)) or all(i==j for i,j in enumerate(perm)):
            continue
        relab = [pidx[tuple(sorted((perm[i],perm[j])))] for i,j in pairs]
        y = [0]
        for b in relab:
            y += [x+(1<<b) for x in y]
        assert all(poly[i]==poly[j] for i,j in enumerate(y))
        reps = {i for i in reps if y[i]>=i}
    print("sizes",cell_sizes,"signings",len(poly),"orbits",len(reps),"values",len(set(poly)))
    assert len(reps)==len(set(poly))


def choices(k,negtype):
    """Simple chains with one or two marking edges; edges and d-flags."""
    line = [(i,i+1,1,1) for i in range(k-1)]
    if negtype=="cyc":
        if k>=3:
            yield line+[(k-1,0,1,1)]
        return
    for i in range(2,k+2):
        for j in range(k+2):
            if j in (k-2,k-1) or (i==k-1 and j==0):
                continue
            if j>k and i<k or i>k:
                continue  # omit duplicates from relabelling the two external targets
            if i<k and i==j and (i==0 or i==k-1):
                continue
            yield line+[(0,i,1,0),(k-1,j,1,0)]


def contract(E,H):
    # Independent sum over assignments of every half-edge to one of two vertices.
    where = defaultdict(list)
    for z,(a,b,da,db) in enumerate(E):
        where[a].append((2*z,da))
        where[b].append((2*z+1,db))
    opts = []
    for c,items in where.items():
        z = []
        for bits in product((0,1),repeat=len(items)):
            if bits.count(0)>2 or bits.count(1)>2:
                continue
            v = (-1)**sum(b*d for (pos,d),b in zip(items,bits))
            z.append((v,[(pos,2*c+b) for (pos,d),b in zip(items,bits)]))
        opts.append(z)
    total = 0
    y = [0]*(2*len(E))
    # The endpoint coordinates H have norm 1, as exact rational numbers.
    vectors = [h for h in H for _ in range(2)]
    for cfg in product(*opts):
        u = 1
        for val,links in cfg:
            u *= val
            for j,x in links:
                y[j] = x
        total += u*forest_weight(zip(y[::2],y[1::2]),vectors)
    return total


def loops(n):
    angles = [(Fraction(1),Fraction(0)),(Fraction(0),Fraction(1)),
              (Fraction(3,5),Fraction(4,5)),(Fraction(5,13),Fraction(-12,13)),
              (Fraction(7,25),Fraction(24,25))]
    r = Random(518393)
    num = Counter()
    for k in range(2,n+1):
        for mode in ("cyc","path"):
            for E in choices(k,mode):
                for _ in range(80):
                    a = [r.choice(angles) for v in range(k+2)]
                    if contract(E,a):
                        break
                else:
                    raise AssertionError(E)
                num[mode]+=1
    print("nonvanishing contractions through",n,"pairs:",dict(num))



def rainbows(quick):
    """Equation (T.7), before summing over orders of the colours."""
    rng = Random(400)
    tested = 0
    for sizes in [(1,2,2),(2,2,2),(2,1,2,1),(3,1,2)] + ([] if quick else [(3,2,3),(2,2,2,2),(2,1,2,1,2)]):
        col = [i for i,u in enumerate(sizes) for j in range(u)]
        n,r = len(col),len(sizes)
        cells = [[x for x in range(n) if col[x]==a] for a in range(r)]
        def edges(word):
            return list(zip(word,word[1:]+word[:1]))
        C = edges(list(range(r)))
        options = [list(product(cells[i],cells[j])) for i,j in C]
        hs = [[[(1,0),(0,1)][w[u]] for u in col] for w in product((0,1),repeat=r)]
        for b in range(2 if quick else 5):
            A = signs(n,{z for z in combinations(range(n),2) if rng.getrandbits(1)})
            free = prod(sum(A[i][j] for i,j in g) for g in options)
            cyc = sum(prod(A[i][j] for i,j in edges(x)) for x in product(*cells))
            z = 0
            for e in product(*options):
                z += prod(A[i][j] for i,j in e)*sum(forest_weight(e,h) for h in hs)
                tested += 1
            assert z==2*(free-cyc)*len(hs)
    print("averaged cycle expansions",tested)


def changes(quick):
    """Independent expansions of the two operations on responses."""
    rng = Random(819473)
    cases = 0
    for n in range(2,5 if quick else 6):
        for b in range(2 if quick else 4):
            A = signs(n,{e for e in combinations(range(n),2) if rng.getrandbits(1)})
            c = [0]*(n//2)+[1]*(n-n//2)
            C = [[1,-1],[-1,4]]
            l = 3
            B = [[l*A[i][j]+C[c[i]][c[j]] if i!=j else 0 for j in range(n)] for i in range(n)]
            units = ((1,0),(0,1))
            vec = [(2,3),(-5,7)]
            for k in [1,2]:
                if k+1>n or k==2 and quick:
                    continue
                h = k+1 if quick else min(k+2,n)
                E = tuple((2*i,2*i+1) for i in range(k))
                obs = response(B,c,E,h,vec*k)
                add = 0
                for j in range(h-k+1):
                    E2 = E+tuple((2*i,2*i+1) for i in range(k,k+j))
                    z = 0
                    for row in product(range(2),repeat=2*j):
                        f = prod(C[row[i]][row[i+1]] for i in range(0,len(row),2))
                        z += f*response(A,c,E2,h,vec*k+[units[a] for a in row])
                    z *= l**(h-k-j)
                    assert z % (2**j*factorial(j))==0
                    add += z//(2**j*factorial(j))
                assert obs==add
                cases += 1
            s = n//2
            R = [row[s:] for row in A[s:]]
            E1 = ((0,1),)
            E2 = ((0,2),(1,3))+tuple((2*i,2*i+1) for i in range(2,s+1))
            for h in range(1,n-s+1):
                rest = response(R,c[s:],E1,h,[units[1]]*2)
                full = response(A,c,E2,h+s,[units[1]]*2+[units[0]]*(2*s))
                assert full==rest*2**(s-1)*factorial(s-1)*factorial(s)
                cases += 1
    print("colour removals and block shifts",cases)

def main():
    quick = "--quick" in sys.argv
    matrix_check(5 if quick else 7)
    functions(5 if quick else 32)
    if quick:
        all_pairs((2,2,1))
    else:
        for sizes in ((2,2,2),(2,2,1,1),(2,1,1,1,1),(3,2,1),(3,3),(3,1,1,1)):
            all_pairs(sizes)
    loops(3 if quick else 6)
    rainbows(quick)
    changes(quick)
    print("PASS")

if __name__=="__main__":
    main()
