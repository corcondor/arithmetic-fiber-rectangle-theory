"""Fixed negative-edge counts, energy coefficients and rectangle pairs.
Run without arguments for all checks. Use --example R [--cubic] to print edges.
Python >= 3.10, standard library, no input files.
"""
import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb, factorial

if not __debug__:
    raise RuntimeError("Enable assertions")


def mul(a,b):
    c = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                c[i+j] += x*y
    return c


def power(a,n):
    b = [1]
    for _ in range(n):
        b = mul(b,a)
    return b


def plus(a,b,sign=1):
    c = [0]*max(len(a),len(b))
    for i,x in enumerate(a):
        c[i] += x
    for i,y in enumerate(b):
        c[i] += sign*y
    return c


def graph(parts,cubic=False):
    # Vertices are created by track. One pair of tracks per stage.
    # The tuple for a cut edge is ordered from an entry to the interior.
    E,colors,cuts = [],[],[]
    for r in parts:
        assert r >= 1
        rows = []
        for stage in range(r):
            row = []
            for line in range(2):
                start = len(colors)
                if cubic:
                    colors += [0,1,1,1,0,0,0,1]
                    finish = start+7
                    E += [(start+i,start+j) for i in (1,2,3) for j in (4,5,6)
                          if (i,j)!=(1,4)]
                    E.append((start+4,finish))
                else:
                    colors += [0,1,0]
                    finish = start+2
                    E.append((start+1,finish))
                e = (start,start+1)
                E.append(e)
                if stage == line == 0:
                    cuts.append(e)
                row.append((start,finish))
            rows.append(row)
        for stage,row in enumerate(rows):
            for _,x in row:
                for y,_ in rows[(stage+1)%r]:
                    E.append((x,y))
    if len(cuts)>1:
        for j,(x,_) in enumerate(cuts):
            E.remove(cuts[j])
            E.append((x,cuts[(j+1)%len(cuts)][1]))
    E = sorted(tuple(sorted(pair)) for pair in E)
    assert len(E)==len(set(E)) and all(x<y for x,y in E)
    degrees = Counter(i for e in E for i in e)
    assert set(degrees)==set(range(len(colors)))
    if cubic:
        assert set(degrees.values())=={3}
        assert all(colors[x]!=colors[y] for x,y in E)
    else:
        assert set(degrees.values())=={2,3}
    assert len(colors)==sum(parts)*(16 if cubic else 6)
    assert len(E)==sum(parts)*(24 if cubic else 8)
    return len(colors),E


def tours(n,E):
    # Plain path extension. The graph construction is not used in this routine.
    adj = [[] for _ in range(n)]
    for j,(x,y) in enumerate(E):
        adj[x].append((y,1<<j))
        adj[y].append((x,1<<j))

    nb = [sum(1<<v for v,b in row) for row in adj]
    def visit(v,S,p,first):
        if not S:
            if first<v:
                for u,k in adj[v]:
                    if u==0:
                        yield p|k
            return
        for u,k in adj[v]:
            if (1<<u)&S:
                # Once v is internal, each of its still unused neighbors
                # needs two possible neighbors among S and the initial 0.
                # For v=0 the test is automatic. For a previous step the
                # same test has already been made, so only neighbors of v
                # can lose an option.
                if any((S>>x)&1 and x!=u and (nb[x]&(S|1)).bit_count()<2
                       for x,_ in adj[v]):
                    continue
                yield from visit(u,S^(1<<u),p|k,first)
    for v,p in adj[0]:
        yield from visit(v,((1<<n)-2)^(1<<v),p,v)


def basis(T):
    B = {}
    h = 0
    for x in T:
        if not h:
            mark = x
        h += 1
        v = x^mark
        while v:
            r = v.bit_length()-1
            if r not in B:
                B[r]=v
                break
            v ^= B[r]
    return h,list(B.values())


def words(B):
    W = [0]
    for b in B:
        W += [v^b for v in W]
    return W


def sphere(m,t):
    # Coefficients for the character of weight t.
    return mul([(-1)**j*comb(t,j) for j in range(t+1)],
               [comb(m-t,j) for j in range(m-t+1)])


def transform(m,B):
    W = words(B)
    hist = Counter(w.bit_count() for w in W)
    out = [0]*(m+1)
    for t,num in hist.items():
        out = plus(out,[num*f for f in sphere(m,t)])
    assert all(x%len(W)==0 for x in out)
    return [x//len(W) for x in out],hist


def energy_direct(m,hist,N):
    # Coefficients of the eigenvector with mean one, in the difference basis.
    D = [m-2*t for t in hist]
    w = list(hist.values())
    total = sum(w)
    v = [[F(1)]*len(D)]
    e = [F(0)]
    for k in range(1,N+1):
        e.append(sum(n*x*z for n,x,z in zip(w,D,v[-1]))/total)
        v.append([-x*v[k-1][j]+sum(e[s]*v[k-s][j] for s in range(1,k+1))
                  for j,x in enumerate(D)])
        assert sum(a*b for a,b in zip(w,v[-1]))==0
    return e


def energy_counts(m,C,N):
    # Recover moments from the counts using the three-term recurrence.
    # Then use formal series reversion, independently of energy_direct.
    poly = [1]
    S = [1]
    for j in range(1,N+1):
        nxt = [0]*(j+1)
        for k,x in enumerate(poly):
            nxt[k+1] += (k+1)*x
            if k:
                nxt[k-1] += (m-k+1)*x
        poly = nxt
        S.append((-1)**j * sum(x*y for x,y in zip(poly,C)))
    E = [0,-S[1]]
    for n in range(2,N+1):
        # P=S^(1-n). Coefficients follow from S P'=(1-n) P S'.
        A = [F(1)]
        for k in range(1,n+1):
            A.append(sum(((2-n)*j-k)*S[j]*A[k-j] for j in range(1,k+1))/k)
        E.append(A[n]/(n-1))
    return E


def small_graphs():
    for n in range(3,6):
        pairs = list(combinations(range(n),2))
        hosts = patterns = 0
        for mask in range(1<<len(pairs)):
            edges = [p for j,p in enumerate(pairs) if mask>>j&1]
            m = len(edges)
            T = list(tours(n,edges))
            if not T:
                continue
            h,B = basis(T)
            assert h==len(set(T))
            C,hist = transform(m,B)
            raw = Counter()
            for x in range(1<<m):
                if len({(t&x).bit_count()%2 for t in T})==1:
                    raw[x.bit_count()] += 1
            assert C==[raw[i] for i in range(m+1)]==C[::-1]
            assert energy_direct(m,hist,m)==energy_counts(m,C,m)
            for k in range(1,m):
                assert 2*(1-F(C[k],comb(m,k))) >= 1-F(C[2],comb(m,2))
            hosts += 1
            patterns += 1<<m
        print("n",n,"hosts",hosts,"signings",patterns)

EVEN = [1,0,6,0,1]
ODD = [0,4,0,4,0]
LOCAL = [1,0,2,8,10,8,2,0,1]


def formula(parts,cubic):
    common = power([1,1],4*sum(parts))
    if cubic:
        common = mul(common,power(LOCAL,2*sum(parts)))
    for j in parts:
        common = mul(common,plus(power(EVEN,j),power(ODD,j)))
    return common


def component():
    E = [(x,y) for x in range(3) for y in range(3,6) if (x,y)!=(0,3)]
    paths = []
    for v in (4,5):
        for u in (1,2):
            P = [0,v,u,9-v,3-u,3]
            paths.append(sum(1<<E.index(tuple(sorted(i))) for i in zip(P,P[1:])))
    assert basis(paths)[0]==4 and len(basis(paths)[1])==3
    D = [0]*9
    for x in range(256):
        if len({(p&x).bit_count()%2 for p in paths})==1:
            D[x.bit_count()]+=1
    assert D==LOCAL
    print("four path masks",paths,"local coefficients",D)


def constructions():
    component()
    for cubic,partitions in (
        (False,[(1,),(2,),(1,3),(2,2),(2,4),(3,3),(3,5),(4,4),(1,2,3)]),
        (True,[(1,),(2,),(3,),(1,1)])):
        for parts in partitions:
            n,E = graph(parts,cubic)
            h,B = basis(tours(n,E))
            assert h==2**((5 if cubic else 1)*sum(parts)-len(parts))
            assert len(B)==(7 if cubic else 1)*sum(parts)-len(parts)
            if len(B)<=15:
                C,hist = transform(len(E),B)
                assert C==formula(parts,cubic)
                assert energy_direct(len(E),hist,6)==energy_counts(len(E),C,6)
            print("cubic" if cubic else "plain",parts,"n",n,"m",len(E),"H",h,"rank",len(B))
    for r in range(1,9):
        for cubic in (False,True):
            A = (r,r+2)
            B = (r+1,r+1)
            m = len(graph(A,cubic)[1])
            f,g = formula(A,cubic),formula(B,cubic)
            h = plus(f,g,-1)
            z = mul(power(mul(EVEN,ODD),r),power([1,-1],8))
            z = mul(z,power([1,1],4*sum(A)))
            if cubic:
                z = mul(z,power(LOCAL,2*sum(A)))
            assert z==h and h[:r]==[0]*r and h[r]==4**r and sum(h)==0
            e,f1 = energy_counts(m,f,r),energy_counts(m,g,r)
            assert e[:r]==f1[:r] and e[r]-f1[r]==(-1)**(r+1)*factorial(r)*4**r
        print("order",r,"delta count",h[r],"delta coefficient",e[r]-f1[r])
    for r in range(1,5):
        for a in range(1,4):
            for b in range(1,4):
                lhs = plus(formula((r,r+a+b),False),formula((r+a,r+b),False),-1)
                rhs = mul(power([1,1],4*(2*r+a+b)),power(mul(EVEN,ODD),r))
                for j in (a,b):
                    rhs = mul(rhs,plus(power(EVEN,j),power(ODD,j),-1))
                assert lhs==rhs
    print("general rectangles",4*3*3)


def spherical_checks():
    total = 0
    for m in range(2,49):
        for k in range(1,m//2+1):
            z = F(m-2*k,m)
            b = [F(1),F(0)]
            for j in range(1,m):
                b.append(F(j,m-j)*(2*z*b[j]-(1-z*z)*b[j-1]))
            A = mul([comb(k,j)*(-2*(m-k))**j for j in range(k+1)],
                    [comb(m-k,j)*(2*k)**j for j in range(m-k+1)])
            assert b==[F(x,comb(m,i)*m**i) for i,x in enumerate(A)]
            K = sphere(m,k)
            for t in range(m+1):
                val = F(K[t],comb(m,t))
                assert val==F(sphere(m,t)[k],comb(m,k))
                assert val==sum(comb(t,j)*z**(t-j)*b[j] for j in range(t+1))
                a,h = sorted([k,min(t,m-t)])
                assert abs(val)<=(1-F(h,4*m))**((a+3)//4)
                total += 1
    print("sphere and moment identities",total)
    for m in (12,32,64,256,1024):
        k = m//4
        exact = F(1,2)+F(sphere(m,4)[k],2*comb(m,k))
        leading = F(17,32)
        second = leading-F(9,16*(m-1))
        residual = m*m*(exact-second)
        assert 0<abs(residual)<10
        print("two tours m",m,"same",exact,"scaled remainder",residual)


def high_orders():
    # Test the alternate lengths directly in short polynomials. The centered
    # variable w means (1-2p)^4, with a common factor 2^(-T) omitted.
    for r in range(1,6):
        for q in range(1,5):
            sides = [[r+j for j in range(h,2*q+1,2)
                      for _ in range(comb(2*q,j))] for h in (0,1)]
            a,b = sides
            assert len(a)==len(b)==2**(2*q-1)
            assert sum(a)==sum(b)==len(a)*(r+q)
            assert [sum(x**j for x in a)-sum(x**j for x in b)
                    for j in range(2*q+1)]==[0]*(2*q)+[factorial(2*q)]
            def mid(P):
                H = [1]
                for length in P:
                    H = mul(H,[2*comb(length,j) if j%2==0 else 0
                               for j in range(min(length,2*q)+1)])[:2*q+1]
                return H
            left,right = mid(a),mid(b)
            assert left[:2*q]==right[:2*q] and left[2*q]!=right[2*q]
            def edge(P):
                H = [1]
                for length in P:
                    H = mul(H,plus(power(EVEN,length),power(ODD,length)))[:r+1]
                return H
            left,right = edge(a),edge(b)
            assert left[:r]==right[:r] and left[r]-right[r]==4**r
    print("prescribed orders at both probabilities",5*4)


def full_law():
    # Count both signs and every number of positive tours by direct choice
    # of negative edges on the first nontrivial pairs.
    for r in range(1,4):
        D = []
        for parts in ((r,r+2),(r+1,r+1)):
            n,E = graph(parts,False)
            T = list(tours(n,E))
            h = len(T)
            L = []
            for j in range(r+1):
                counts = Counter()
                for sel in combinations(range(len(E)),j):
                    mask = sum(1<<v for v in sel)
                    counts[sum((mask&t).bit_count()%2==0 for t in T)] += 1
                L.append(counts)
            D.append(L)
        assert D[0][:r]==D[1][:r]
        delta = [D[0][-1][j]-D[1][-1][j] for j in range(h+1)]
        assert delta==[4**r//2 if j in (0,h) else -4**r if j==h//2 else 0
                       for j in range(h+1)]
        print("first change in full histogram",r,"H",h,"nonzero entries",
              [(k,t) for k,t in enumerate(delta) if t])

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--example", type=int, help="positive order r for a pair of graphs")
    p.add_argument("--cubic", action="store_true", help="use the cubic bipartite construction")
    args = p.parse_args()
    if args.example is not None:
        r = args.example
        if r<1:
            p.error("r must be positive")
        for part in ((r,r+2),(r+1,r+1)):
            n,E = graph(part,args.cubic)
            print("#",part,"n",n,"m",len(E))
            for x,y in E:
                print(x,y)
        return
    small_graphs()
    constructions()
    spherical_checks()
    high_orders()
    full_law()


if __name__ == "__main__":
    main()
