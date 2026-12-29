"""Sparse negatives and the transition in length. Pure Python 3.10+."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, permutations
from math import comb, factorial, prod

if not __debug__:
    raise RuntimeError("Enable assertions")


def edge(x,y):
    return (x,y) if x<y else (y,x)


def order(G):
    return max((j for i,j in G),default=-1)+1


def star(m):
    return tuple((0,i+1) for i in range(m))


def match(m):
    return tuple((2*i,2*i+1) for i in range(m))


def cycle(m):
    return tuple(sorted(edge(i,(i+1)%m) for i in range(m)))


def join(A,B):
    k=order(A)
    return A+tuple((i+k,j+k) for i,j in B)


@lru_cache(None)
def canon(G):
    """An isomorphism key for one connected component by partition refinement."""
    n=order(G)
    adj=[set() for _ in range(n)]
    for i,j in G:
        adj[i].add(j)
        adj[j].add(i)

    def visit(cells):
        while True:
            new=[]
            for cell in cells:
                parts=defaultdict(list)
                for v in cell:
                    parts[tuple(len(adj[v]&C) for C in cells)].append(v)
                new.extend(set(parts[z]) for z in sorted(parts))
            if len(new)==len(cells):
                break
            cells=new
        if len(cells)==n:
            ren={next(iter(c)):i for i,c in enumerate(cells)}
            return tuple(sorted(edge(ren[a],ren[b]) for a,b in G))
        _,i=min((len(c),i) for i,c in enumerate(cells) if len(c)>=2)
        best=None
        reps=[]
        for v in sorted(cells[i]):
            if any(adj[v]-{u}==adj[u]-{v} for u in reps):
                continue
            reps.append(v)
            g=visit(cells[:i]+[{v},cells[i]-{v}]+cells[i+1:])
            if best is None or g<best:
                best=g
        return best
    return visit([set(range(n))])


@lru_cache(None)
def connected(m):
    if m==1:
        return (star(1),)
    out=set()
    for g in connected(m-1):
        n=order(g)
        for e in combinations(range(n+1),2):
            if e not in g:
                out.add(canon(tuple(sorted(g+(e,)))))
    return tuple(sorted(out))


def shapes(m,low=(1,0)):
    # Multisets of connected graphs. A connected graph can be pruned by
    # removing an edge on a cycle, or a leaf of a tree.
    if not m:
        yield ()
    for k in range(low[0],m+1):
        for i,g in enumerate(connected(k)):
            if (k,i)>=low:
                for tail in shapes(m-k,(k,i)):
                    yield join(g,tail)


def components(G):
    V={a for e in G for a in e}
    while V:
        seen={min(V)}
        while True:
            t=seen|{i for i,j in G if j in seen}|{j for i,j in G if i in seen}
            if t==seen:
                break
            seen=t
        yield tuple((i,j) for i,j in G if i in seen)
        V-=seen


def degrees(G):
    return Counter(x for e in G for x in e)


def label(G):
    if len(G)==1:
        return "E"
    if len(G)==2:
        return "P2"
    q=sorted(degrees(G).values())
    if q==[2]*len(G):
        return "C"+str(len(G))
    if q[-1]==len(G):
        return "S"+str(len(G))
    if q[-1]==2:
        return "P"+str(len(G))
    return ".".join(str(x)+str(y) for x,y in G)


def describe(G):
    return "+".join(label(C) for C in components(G))


def inventory(G):
    M=Counter()
    for j in range(1,len(G)+1):
        for L in combinations(G,j):
            if max(degrees(L).values())>2:
                continue
            pieces=list(components(L))
            c=sum(min(degrees(p).values())==2 for p in pieces)
            if not c:
                M[j,len(pieces)]+=1
            elif len(pieces)==1:
                M[j,0]+=1
    return M


def falling(n,j):
    return prod(range(n-j+1,n+1))


def count(n,k,inv):
    total=0
    for (j,p),v in inv.items():
        if j+p>k:
            continue
        copies=int(k==j) if p==0 else (1<<(p-1))*comb(n-j-p,k-j-p)*factorial(k-j-1)
        total+=(-2)**(j-1)*v*copies
    return total


def check_direct():
    # Sum the actual circle signs using a character transform on all edges.
    # A separate enumeration uses each starting point only at the least vertex.
    for n in range(3,7):
        E=list(combinations(range(n),2))
        idx={e:1<<i for i,e in enumerate(E)}
        top=1<<len(E)
        subsets=[g for j in range(1,min(5,len(E))+1) for g in combinations(E,j)]
        inv=[(sum(idx[e] for e in g),inventory(g)) for g in subsets]
        for k in range(3,n+1):
            t=[0]*top
            for v in combinations(range(n),k):
                for p in permutations(v[1:]):
                    if p[0]<p[-1]:
                        q=v[:1]+p+v[:1]
                        t[sum(idx[edge(x,y)] for x,y in zip(q,q[1:]))]+=1
            for i in idx.values():
                for z in range(0,top,2*i):
                    for l in range(z,z+i):
                        x,y=t[l],t[l+i]
                        t[l],t[l+i]=x+y,x-y
            assert t[0]==falling(n,k)//(2*k)
            for x,P in inv:
                assert t[0]-t[x]==2*count(n,k,P)
        print("circle transform",n,"tests",len(inv)*(n-2))
    ms=inventory(star(2))
    mm=inventory(match(2))
    for n in range(5,46):
        for k in range(4,n+1):
            a,b=count(n,k,ms),count(n,k,mm)
            assert (a-b)*(n-3)==2*falling(n-3,k-3)*(2*k-n-3)
            if k==n and n<=9:
                print("two negative edges",n,"tour star",a,"matching",b)


def stats(G):
    A=sum(comb(v,2) for v in degrees(G).values())
    B=sum(comb(v,3) for v in degrees(G).values())
    T=P=0
    for g in combinations(G,3):
        d=sorted(degrees(g).values())
        T+=d==[2,2,2]
        P+=d==[1,1,2,2]
    Z=0
    for g in combinations(G,4):
        if max(degrees(g).values())>2 or any(set(h)<=set(g) for h in triangles(G)):
            Z+=1
        elif sorted(degrees(g).values())==[2,2,2,2]:
            Z+=1
    return A,B+T,P,Z


@lru_cache(None)
def triangles(G):
    return [h for h in combinations(G,3) if len(degrees(h))==3]


def poly(m,d,j,p):
    # Descending coefficients, including leading zeros for degrees below 2m-3.
    # Multiply the difference b_k-m P_1 by (n-3)_(2m-3)/P_a.
    v=[(-2)**(j-1)]
    for a in [d+1-2*j-2*i for i in range(p-1)]+list(range(1-2*m,1-j-p)):
        v=[x+a*y for x,y in zip(v+[0],[0]+v)]
    return [0]*(j-2)+v


def value(v,n):
    z=0
    for a in v:
        z=z*n+a
    return z


def shift(v,n):
    # Coefficients at n+x. Horner with polynomial coefficients.
    z=[v[0]]
    for a in v[1:]:
        z=[x+n*y for x,y in zip(z+[a],[0]+z)]
    return z


def threshold(diff,n0):
    a=next((j for j in range(len(diff)) if diff[j]),len(diff))
    if a==len(diff):
        return n0
    diff=diff[a:]
    assert diff[0]>0
    def ok(n):
        z=shift(diff,n)
        return z[-1]>0 and min(z)>=0
    if ok(n0):
        return n0
    lo=n0
    hi=2*n0
    while not ok(hi):
        lo=hi
        hi*=2
    while hi-lo>1:
        mid=(lo+hi)//2
        if ok(mid):
            hi=mid
        else:
            lo=mid
    return hi


def minus(a,b):
    return tuple(x-y for x,y in zip(a,b))


def compute(m,d,graphs):
    P={(j,p):poly(m,d,j,p) for j in range(2,m+1) for p in range(1,j+1)}
    # Large enough that every forest fits and no whole circle contributes.
    n0=max(2*m,4*m-3-d,3+d)
    polys=[]
    for g,inv,st in graphs:
        row=[0]*(2*m-2)
        for z,w in inv.items():
            if z in P:
                row=[x+w*y for x,y in zip(row,P[z])]
        polys.append(tuple(row))
    M=polys[0]
    assert graphs[0][0]==match(m)
    mn,mx=min(polys),max(polys)
    req=n0
    for pol,(G,inv,(A,B,Q,Z)) in zip(polys,graphs):
        diff=minus(pol,M)
        a=d*A-2*B
        b=(d-3)*B-Q+(2-d)*(m-2)*A+2*Z
        assert diff[0]==0 and diff[1]==2*a
        if m>=3:
            assert diff[2]==4*b-2*a*sum(range(4,2*m))
        assert 3*B<=(m-2)*A
        req=max(req,threshold(minus(pol,mn),req),threshold(minus(mx,pol),req))
    n=req+(req+d+3)%2
    k=(n+d+3)//2
    if -2<=d<=2*m:
        for pol,(G,inv,st) in zip(polys,graphs):
            u=count(n,k,inv)-m*falling(n-2,k-2)
            assert u*falling(n-3,2*m-3)==value(pol,n)*falling(n-3,k-3)
    small=[G for pol,(G,_,_) in zip(polys,graphs) if pol==mn]
    large=[G for pol,(G,_,_) in zip(polys,graphs) if pol==mx]
    if m>=4:
        assert len(small)==1
        if 3*d<=2*(m-2):
            assert max(degrees(small[0]).values())==m
        else:
            assert small[0]==match(m)
        if d<0:
            assert large==[match(m)]
        if d in (0,1):
            assert len(large)==1 and sorted(degrees(large[0]).values())==[2]*m
            assert sorted(len(c) for c in components(large[0]))==[4]*(m//4-1)+[4+m%4]
        if d>2*(m-2):
            assert len(large)==1 and max(degrees(large[0]).values())==m
        if (m,d)==(5,2):
            for n in range(17,100,2):
                k=(n+5)//2
                b=count(n,k,inventory(star(5)))-count(n,k,inventory(match(5)))
                assert b*(n-3)*prod(n-a for a in (8,6,5,4))==(
                    -8*(17*n*n-243*n+886)*falling(n-3,k-3))
    # Evaluate the few smaller admissible orders. No coefficient comparison
    # is applied at a length where a whole selected circle may fit.
    bad=[]
    for n in range(max(2*m,3+d,5-d),req):
        if (n+d+3)%2:
            continue
        k=(n+d+3)//2
        assert 4<=k<=n
        weights={key:count(n,k,{key:1}) for key in
                 set(key for _,inv,_ in graphs for key in inv)}
        vals=[sum(w*weights[key] for key,w in inv.items()) for g,inv,st in graphs]
        a=min(vals)
        b=max(vals)
        low=[graphs[i][0] for i,x in enumerate(vals) if x==a]
        high=[graphs[i][0] for i,x in enumerate(vals) if x==b]
        if low!=small or high!=large:
            bad.append((n,k,low,high))
    return tuple(describe(g) for g in small),tuple(describe(g) for g in large),req,bad


def extra_checks():
    # Adding a common neighbor carries the triangle / three-star equality
    # of all path forest counts to the seven-edge pair.
    G=((0,3),(0,4),(1,3),(1,4),(2,3),(2,4),(3,4))
    H=((0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4))
    v,u=inventory(G),inventory(H)
    assert u-v==Counter({(3,0):1}) and not (v-u)
    for n in range(5,30):
        assert [count(n,k,v)-count(n,k,u) for k in range(3,n+1)]==[-4]+[0]*(n-3)
    print("seven-edge pair",sorted(v.items()))
    # A second integer check for arbitrary degree of the special vertex.
    checked=0
    for n in range(6,25):
        for d in range(2,n//2+1):
            G=star(d)
            P=inventory(G)
            S=n-1-2*d
            for a,b,w in ((1,2,-1),(1,d+1,0),(d+1,d+2,1)):
                Q=inventory(G+((a,b),))
                for k in range(4,n+1):
                    M=(n-k)*(n-3)*(n-4)+2*w*(S-2*w)*(n-4)
                    M+=(k-4)*((S-2*w)**2-(n-3))
                    assert (count(n,k,Q)-count(n,k,P))*falling(n-2,3)==(
                        M*falling(n-2,k-2))
                    checked+=1
    print("one exterior edge",checked)
    # Compare the cubic regular case (d=2) on six vertices at nine edges.
    # The triangle-free maximizer in the limit is K_33.
    G=tuple((u,v) for u in range(3) for v in range(3,6))
    A,B,P,Z=stats(G)
    assert (A,B,P,Z)==(18,6,36,45)
    assert Z==(9-3)*B+P//4
    print("nine-edge biclique",A,B,P,Z)


def proof_tables(m):
    gs=[(g,inventory(g),stats(g)) for g in shapes(m)]
    print("edges",m,"shapes",len(gs),"connected",len(connected(m)))
    assert len(gs)==[1,1,2,5,11,26,68,177,497][m]
    R=14*(m-2)
    groups=[]
    bound=0
    bad=[]
    for d in range(-R,R+1):
        a,b,N,exception=compute(m,d,gs)
        bad+=exception
        bound=max(bound,N)
        if groups and groups[-1][2:]==(a,b):
            groups[-1]=(groups[-1][0],d,a,b)
        else:
            groups.append((d,d,a,b))
    for lo,hi,a,b in groups:
        print("  d",lo,hi,"min",",".join(a),"max",",".join(b))
    print("  direct shift bound",bound,"smaller exceptional pairs",len(bad))
    if bad:
        for n,k,lo,hi in sorted(bad):
            print("  exception",n,k,"min",",".join(describe(g) for g in lo),
                  "max",",".join(describe(g) for g in hi))
        n,k,lo,hi=max(bad)
        print("  last exception",n,k,"min",",".join(describe(g) for g in lo),
              "max",",".join(describe(g) for g in hi))
    print("  all n >=",1+max([n for n,k,_,_ in bad]+[2*m-1]))
    return 1+max([n for n,k,_,_ in bad]+[2*m-1])


if __name__=="__main__":
    check_direct()
    extra_checks()
    sizes=[proof_tables(m) for m in range(2,9)]
    print("joint bound",max(sizes))
    assert sizes==[4,9,13,17,41,47,57]
