"""Finite checks behind the phase and rank bounds. Requires Python 3.10+.
Uses exact arithmetic for configurations and for the expansion of the distinct
label condition. Floating point checks on the test polynomials are separate.
No finite calculation here tests a limiting probability."""
from collections import Counter,defaultdict
from itertools import combinations,permutations,product
from math import pi,comb,prod,cos,sin,log,exp,sqrt
from cmath import exp as cexp
from functools import reduce
from operator import xor
from argparse import ArgumentParser
from cumulants import (joint,valid_sets,compression,outer_edges,glue,Partition)
from flat import covers,groups,ncomp

if not __debug__:
    raise RuntimeError("Run without -O")


def rank(A):
    piv={}
    for x in A:
        while x:
            j=x.bit_length()
            if j not in piv:
                piv[j]=x
                break
            x^=piv[j]
    return len(piv)


def chains(occ,forced):
    # Identify the paths of double edges left after cutting at endpoints
    # incident to a mark, vertices with >=3 visits, and internal vertices.
    near=defaultdict(list)
    for a,b in occ:
        near[a].append((a,b))
        near[b].append((a,b))
    edges=set(e for e,Z in occ.items() if Z.bit_count()==2)
    out=[]
    for v in sorted(forced):
        for e in near[v]:
            if e not in edges:
                continue
            start=e
            w=v
            trail=[]
            while True:
                trail.append(e)
                edges.remove(e)
                w=e[0]^e[1]^w
                if w in forced:
                    break
                assert len(near[w])==2
                e=next(t for t in near[w] if t!=e)
                assert occ[e]==occ[start]
            out.append((v,w,occ[start],tuple(trail)))
    assert not edges
    return out


def budgets(P,r,outer,stats,exhaustive):
    # Try all subsets of the paths that have no rapid cancellation.
    n=len(P)
    k=r-len(groups([a[2] for a in P],r))
    tri=[]
    for v,h in outer.items():
        if h!=3:
            continue
        ids=[i for i,(x,y,ab,p) in enumerate(P) for u in (x,y) if u==v]
        assert len(ids)==3 and reduce(xor,(P[i][2] for i in ids))==0
        tri.append(sum(1<<i for i in ids))
    # Check all admissible subsets in small tests and two choices otherwise.
    assert len(tri)==sum(d==3 for d in outer.values())
    if exhaustive:
        choices=range(1<<n)
    else:
        choices={0,sum(1<<i for i,a in enumerate(P) if (a[2]&5).bit_count()==1)}
    for mask in choices:
        if any(mask&t==t for t in tri):
            continue
        active=[P[i][2] for i in range(n) if mask>>i&1]
        j=rank(active)
        assert 2*(len(active)-j)<=2*(n-k)-len(tri)
        stats["forests"]+=1
    return k


def marked(occ,vis,wts,marks,D,stats,all_forests):
    r=len(wts)
    V,tree,l=ncomp(marks)
    m=len(V)
    u=m-l
    y2=r-2*u
    assert len(marks)<=r-1 and m>=2*l and len(tree)==u
    a=sum(vis[x] for x in V)-2*r
    assert a>=max(0,-y2)
    outer={v:h for v,h in vis.items() if v not in V}
    rare={e:z for e,z in occ.items() if z.bit_count()>2 or e in marks}
    out={e:z for e,z in rare.items() if not set(e)<=V}
    U=len(out)
    B=sum(z.bit_count()//2 for z in out.values())
    W=sum(z.bit_count()//2 for z in rare.values())
    E2=sum(max(0,h-4) for h in outer.values())
    assert B<=8*U+E2
    omit=[e for e in occ if e not in rare]
    G=groups((occ[e] for e in omit),r)
    c=len(G)
    lengths=[sum(z>>i&1 for z in occ.values()) for i in range(r)]
    T=sum(j==sum(z>>i&1 for e,z in occ.items() if set(e)<=V) for i,j in enumerate(lengths))
    assert 2*W<=r+a+T+2*B
    assert c<=max(1,a+y2+T+2*B)
    if min(lengths)>=5:
        assert 6*c-r<=2*W
    d=r-rank(occ.values())
    rows=[reduce(xor,(wts[i] for i in range(r) if g>>i&1)) for g in G]
    assert rank(rows)==c-d
    if c>1:
        assert all(z.bit_count()>=3 for z in rows)
        assert 3*d<=2*W-len(rare)
    t=d-1
    assert 0<=t<=W-len(rare)
    assert 3*t<=2*W-u-U
    if min(lengths)>=5:
        gap2=2*(W-u-t)+E2
        assert 6*c-3*gap2<=3*r-2*y2-2*U-3*E2
    f=V|{v for v,h in vis.items() if h>=3}
    L=chains(occ,f)
    P=[t for t in L if t[3][0] not in marks]
    assert sum(len(t[3]) for t in L if t[3][0] in marks)==sum(z.bit_count()==2 for e,z in occ.items() if e in marks)
    assert all(all(e not in marks for e in t[3]) for t in P)
    k=budgets(P,r,outer,stats,all_forests)
    assert k==r-c
    b3=sum(x==3 for x in outer.values())
    assert 2*len(P)-b3==4*D+4*m-2*r-a-2*W-E2
    stats["markings"]+=1
    stats["long"]+=min(lengths)>=5
    stats["residual"]+=c>1
    stats["dependencies"]+=d>1


def test(n,r,full):
    edges={e:1<<i for i,e in enumerate(combinations(range(n),2))}
    masks=[]
    cycles=[]
    for j in range(3,n+1,2):
        for S in combinations(range(n),j):
            for L in permutations(S[1:]):
                if L[0]>L[-1]:
                    continue
                z=S[:1]+L
                cycles.append(z)
                masks.append(sum(edges[min(x,y),max(x,y)] for x,y in zip(z,z[1:]+z[:1])))
    stats=Counter()
    for ind in valid_sets(masks,r):
        wts=[masks[i] for i in ind]
        if not joint(wts):
            continue
        C=[cycles[i] for i in ind]
        vis=Counter(v for cyc in C for v in cyc)
        occ=defaultdict(int)
        for i,z in enumerate(C):
            for x,y in zip(z,z[1:]+z[:1]):
                occ[min(x,y),max(x,y)]|=1<<i
        D=sum(map(len,C))//2-len(vis)
        assert D>=r-2
        P=chains(occ,{v for v,h in vis.items() if h>=3})
        B=sum(z.bit_count()//2 for z in occ.values() if z.bit_count()>2)
        E2=sum(max(0,h-4) for h in vis.values())
        assert 2*len(P)-sum(h==3 for h in vis.values())==4*D-2*B-E2
        budgets(P,r,vis,stats,full)
        stats["diagrams"]+=1
        for mk in covers(occ,r):
            marked(occ,vis,wts,mk,D,stats,full)
    print("Odd cycles",n,r,*sorted(stats.items()),flush=True)

def internal(n,s,F,maxr,full):
    inside=set(combinations(range(s),2))
    weights={e:1<<j for j,e in enumerate(e for e in combinations(range(n),2) if e not in inside)}
    paths=[]
    words=[]
    for j in range(3,n+1,2):
        for A in combinations(range(n),j):
            if A[-1]<s:
                continue
            for rest in permutations(A[1:]):
                if rest[0]>rest[-1]:
                    continue
                C=A[:1]+rest
                E={tuple(sorted((C[i-1],C[i]))) for i in range(j)}
                if len(F&E)%2!=1:
                    continue
                p=compression(C,s)
                paths.append(p)
                words.append(sum(weights[e] for e,_,_ in outer_edges(p)))
    stats=Counter()
    for r in range(2,maxr+1):
        for ind in valid_sets(words,r):
            X=[words[i] for i in ind]
            if not joint(X):
                continue
            corner,occ,Q=glue([paths[i] for i in ind],s)
            h=sum(len(V)-1 for V in corner)
            z=sum(V[0]<s for V in corner)
            star={Q.root(i) for i,V in enumerate(corner) if V[0]<s}
            c=len(star)
            c1=len(star-{Q.root(i) for i,V in enumerate(corner) if len(V)>1})
            assert c1<=min(c-1,z-r)
            H=len(corner)//2
            outer=Counter(V[0] for V in corner if V[0]>=s)
            D2=2*(H-len(outer)-r)+h
            assert D2>=r-2
            if r==2 and D2==0:
                assert z==h==2 and c==1
                stats["leading"]+=1
                continue
            if r==2:
                assert h+z>4
            masks={e:sum(1<<x[0] for x in U) for e,U in occ.items()}
            P=chains(masks,set(range(s))|{v for v,j in outer.items() if j>=3})
            k=budgets(P,r,outer,stats,full)
            b3=sum(hh==3 for hh in outer.values())
            E2=sum(max(0,hh-4) for hh in outer.values())
            B=sum(len(A)//2 for A in occ.values() if len(A)>2)
            U=sum(len(A)>2 for A in occ.values())
            assert 2*len(P)-b3==2*D2+4*r-2*h-z-2*B-E2
            assert 2*B<=16*U+2*E2
            assert r-k<=max(1,2*B)
            stats["diagrams"]+=1
            stats["two"]+=r==2
            stats["repeated"]+=B>0
    print("Fixed interior",n,s,len(F),*sorted(stats.items()),flush=True)


def columns():
    # Values in the scaled profiles of Section 26.31.
    for L in (12,24,48,96):
        R=16*L
        ix=range((L+5)//6,L//3+1)
        w=[sum((min(L-1,h-k)-max(0,h-k-3*L+1)+1)*comb(L,k)
               for k in range(L+1) if 0<=h-k<4*L-1)
           for h in range(5*L-1)]
        w=[a/(L*2**L) for a in w]
        assert max(w)==1 and min(w)>0 and all(t==1 for t in w[2*L:3*L])
        co=[(-1.)**(i%5) for i in ix]
        v=[t*sum(a*cos(2*pi*p*(h+2*L)/L) for p,a in zip(ix,co))
           for h,t in enumerate(w)]
        q=sum(t*t for t in v)
        assert L*len(ix)/2-1e-6<=q<=5*L*len(ix)/2+1e-6
        def polys(z):
            a=sum(t*z**(2*(h+2*L)+1) for h,t in enumerate(v))
            def seq(k,y):
                return k if abs(y-1)<1e-10 else (1-y**k)/(1-y)
            b=0j
            for m,sign in zip(ix,co):
                for u in (1,-1):
                    y=z*z*cexp(2j*pi*u*m/L)
                    b+=sign*z*y**(2*L)*seq(L,y)*seq(3*L,y)*((1+y)/2)**L/(2*L)
            assert abs(a-b)<1e-7*max(1,abs(a))
            return a
        for l in range(128):
            polys(cexp(2j*pi*l/128+(l%3)/R))
        # Three phases that avoid the exceptional arcs cannot have
        # all three pair sums in a sufficiently short interval mod pi.
        rays=list(range(8,17))+list(range(32,41))
        dist=lambda a: min(a%48,(-a)%48)
        cases=0
        for a,b,c in product(rays,repeat=3):
            assert 3*max(dist(a+b),dist(b+c),dist(a+c))>=dist(2*a)
            assert max(dist(a+b),dist(b+c),dist(a+c))>=5
            cases+=1
        print("Windows",L,len(ix),"phases",cases,"frame ratio",round(q/(L*len(ix)),6),flush=True)

def paths():
    """Check injectivity by three different sums, including split paths."""
    from math import factorial
    from cumulants import partitions

    def matmul(A,B):
        bt=list(zip(*B))
        return [[sum(x*y for x,y in zip(row,col)) for col in bt] for row in A]

    def check(n,endpoints,orders,colors):
        b=max(max(e) for e in endpoints)+1
        chains=[]
        E=[]
        m=b
        signs=[[(-1)**((x*y+x+y+int(x==y))%5 in {1,2}) for x in range(n)] for y in range(n)]
        plain=[[1]*n for i in range(n)]
        matrices=[plain,signs]
        powers=[[A] for A in matrices]
        for t,M in enumerate(matrices):
            for i in range(1,max(orders)):
                powers[t].append(matmul(powers[t][-1],M))
        for (a,z),length,t in zip(endpoints,orders,colors):
            chain=[a,*range(m,m+length-1),z]
            E.extend((i,j,t) for i,j in zip(chain,chain[1:]))
            chains.append((chain,t))
            m+=length-1
        def weight(ass):
            return prod(matrices[t][ass[x]][ass[y]] for x,y,t in E)

        direct=sum(weight(q) for q in permutations(range(n),m))
        both=0
        rows=0
        for part in partitions(tuple(range(m))):
            mu=prod((-1)**(len(row)-1)*factorial(len(row)-1) for row in part)
            cut={x:i for i,row in enumerate(part) for x in row if len(row)>1 or x<b}
            remap={v:i for i,v in enumerate(sorted(set(cut.values())))}
            arcs=[]
            for path,t in chains:
                pos=[i for i,x in enumerate(path) if x in cut]
                arcs.extend((remap[cut[path[a]]],remap[cut[path[j]]],powers[t][j-a-1])
                            for a,j in zip(pos,pos[1:]))
            collapsed=sum(prod(A[q[i]][q[j]] for i,j,A in arcs)
                          for q in product(range(n),repeat=len(remap)))
            if m<=5:
                pos={x:i for i,row in enumerate(part) for x in row}
                subtotal=sum(weight([q[pos[x]] for x in range(m)]) for q in product(range(n),repeat=len(part)))
                assert subtotal==collapsed
            both+=mu*collapsed
            rows+=1
        assert direct==both
        return rows,direct

    samples=[
        (4,[(0,1)]*3,[1,2,2],[1,0,1]),
        (5,[(0,1)]*3,[1,2,3],[1,1,1]),
        (6,[(0,1)]*3,[2,2,3],[0,1,1]),
        (6,[(0,1),(1,2),(2,3),(3,0),(0,2),(1,3)],[2,1,1,2,1,1],[1,0,1,0,1,1]),
        (6,[(0,1),(1,2),(2,3),(3,0),(0,2),(1,3)],[1,1,3,1,1,1],[1,1,0,1,1,0]),
    ]
    print("Distinct labels, partition expansion and cut paths",*[check(*s) for s in samples],flush=True)


def contour():
    # Integrate on a circle made larger near exceptional directions.
    # Check Cauchy coefficient extraction against a direct interval sum.
    from cmath import exp as ew
    from itertools import product
    a=[0,0,0,7,0,-3,0,6,0,-5,0,1]
    def vals(N):
        z=[]
        for l in range(N):
            th=2*pi*l/N
            angle=.05+.08*cos(2*th)**2
            dz=-.16*sin(4*th)
            x=ew(angle+1j*th)
            w=(1-dz*1j)/N*sum(c*x**j for j,c in enumerate(a))
            z.append((x,w))
        return z
    Z=vals(56)
    checked=0
    for ranges in [(range(1,5),range(1,5),range(1,7)),(range(2,4),range(3,8),range(1,4))]:
        direct=sum(a[x+y]*a[y+z]*a[x+z] for x,y,z in product(*ranges))
        def table(A):
            return [[sum((x*y)**(-k) for k in A) for x,b in Z] for y,c in Z]
        L,M,N=map(table,ranges)
        got=sum(b*c*d*L[i][j]*M[j][k]*N[k][i]
                for i,(x,b) in enumerate(Z) for j,(y,c) in enumerate(Z) for k,(z,d) in enumerate(Z))
        assert abs(got-direct)<1e-6
        assert direct==0   # three odd faces cannot appear in a double cover
        checked+=1
    for C in [range(1,7),range(2,9)]:
        got=sum(b*d*sum((x*y)**(-j) for j in C)**2 for x,b in Z for y,d in Z)
        exact=sum(a[i+j]**2 for i,j in product(C,repeat=2) if i+j<len(a))
        assert exact and abs(got-exact)<1e-6
        checked+=1
    print("Deformed contour identity",checked,flush=True)


if __name__=="__main__":
    parser=ArgumentParser()
    parser.add_argument("--quick",action="store_true")
    quick=parser.parse_args().quick
    columns()
    contour()
    paths()
    for n,r in ((4,4),(5,4),(5,6),(6,4)):
        if not quick or (r==4 and n<=5):
            test(n,r,n<=5 and r<=4)
    for n,s,F,m in [(5,2,{(0,1)},6),(5,3,{(0,1),(1,2)},5),
                    (6,3,{(0,1),(0,2),(1,2)},4),(6,4,{(0,1),(2,3)},4)]:
        if not quick or n<=5:
            internal(n,s,F,m,True)
    print("PASS")
