"""Check the two stored Walsh layers and the residual rectangle moves.

All finite cycle sums, rectification of columns, ranks and fibres below
are exact. Small m does not imply the high-probability statements.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from itertools import combinations, product
from math import comb, factorial

if not __debug__:
    raise RuntimeError("Run without -O")


def pm(v):
    return 1-2*(v & 1)


def mat(m, X, A, z=0, I=0):
    k=len(X)
    S=[[0]*(m+k) for _ in range(m+k)]
    for i,j in combinations(range(m+k),2):
        if j<m:
            v=pm((z>>i)^(z>>j)^((I>>i)&(I>>j)))
        elif i<m:
            v=pm(X[j-m]>>i)
        else:
            v=A[i-m,j-m]
        S[i][j]=S[j][i]=v
    return S


def cycles(S, top):
    # For paths with prescribed vertex set and least vertex as start,
    # keep the signed sum by their last vertex.
    n=len(S)
    out=[0]*(top+1)
    for a in range(n-2):
        layer={(1<<a,a):1}
        for ell in range(2,min(top,n-a)+1):
            nxt=defaultdict(int)
            for (mask,t),x in layer.items():
                if x:
                    for b in range(a+1,n):
                        if not mask>>b&1:
                            nxt[mask|1<<b,b]+=x*S[t][b]
            if ell>=3:
                out[ell]+=sum(u*S[a][b] for (_,b),u in nxt.items())
            layer=nxt
    assert all(x%2==0 for x in out)
    return tuple(x//2 for x in out)


def triangle(S):
    return sum(S[i][j]*S[i][k]*S[j][k] for i,j,k in combinations(range(len(S)),3))


def phi(X, S, i):
    return pm((S&X[i]).bit_count())


def match(u):
    if u:
        i=u&-u
        for j in (1<<a for a in range(u.bit_length()) if u>>a&1 and 1<<a!=i):
            for v in match(u-i-j):
                yield (i+j,)+v
    else:
        yield ()


def rowm(X,E,S,M):
    # Use the odd cuts of an arbitrary perfect matching.
    d=len(M)
    T=[0]*len(E)
    for i in range(S+1):
        if (i&S)!=i or not i.bit_count()%2 or sum(0<(e&i)<e for e in M)!=1:
            continue
        f=factorial(i.bit_count()//2)*factorial((S-i).bit_count()//2)*(-1)**(d-1)
        for k,(a,b) in enumerate(E):
            T[k]+=f*phi(X,i,a)*phi(X,S-i,b)
    return T


def maprows(m,X):
    E=list(combinations(range(len(X)),2))
    for s in range(1,1<<m):
        if s.bit_count()%2==0:
            for M in match(s):
                yield rowm(X,E,s,M)


def rank(rows):
    basis={}
    for row in rows:
        r=list(map(Fr,row))
        for i,a in enumerate(r):
            if a:
                if i not in basis:
                    basis[i]=[x/a for x in r]
                    break
                for j,b in enumerate(basis[i]):
                    r[j]-=a*b
    return len(basis)


def walsh_check(m,X,A,B,quick):
    assert triangle(mat(m,X,A))==triangle(mat(m,X,B))
    masks=[0] if quick else [0]+[(1<<i)+(1<<j) for i,j in combinations(range(m),2)]
    saved=changed=0
    for I in masks:
        delta=[]
        for z in range(1<<(m-1)):
            p,q=(cycles(mat(m,X,C,z,I),3*(m//2)+1) for C in (A,B))
            delta.append([v-w for v,w in zip(p,q)])
        for s in range(1,1<<m):
            d,r=divmod(s.bit_count(),2)
            if r or I&~s or I.bit_count()>d:
                continue
            for ell in [3*d,3*d+1]:
                assert not sum(pm((s&z).bit_count())*v[ell] for z,v in enumerate(delta))
                saved+=1
        changed+=sum(any(v) for v in delta)
    print("Retained Walsh entries",saved,"equal, raw settings with difference",changed)
    assert changed>0


def witness(quick,m):
    X=[0,1,6,7,10]
    k=len(X)
    E=list(combinations(range(k),2))
    F=[(i,j) for i in (0,1) for j in (2,3)]
    alt=[pm(a+b) if (a,b) in F else 0 for a,b in E]
    assert all(min((x^y).bit_count(),m-(x^y).bit_count())>=2
               for i,x in enumerate(X) for j,y in enumerate(X) if i<j and (i,j) not in [(0,1),(2,3)])
    rows=list(maprows(m,X))
    r=rank(rows)
    assert r=={5:8,6:9}[m]
    assert all(sum(x*y for x,y in zip(row,alt))==0 for row in rows)
    print("K",m+k,"X",X,"rows",len(rows),"rank",r,"exterior edges",len(E))
    groups=defaultdict(list)
    full=Counter()
    cnt=0
    example=None
    for a in product((1,-1),repeat=len(E)):
        A=dict(zip(E,a))
        v=tuple(sum(x*y for x,y in zip(a,row)) for row in rows)
        groups[v].append(a)
        # The actual signed triangle sum from all ten vertices.
        c=triangle(mat(m,X,A))
        full[v,c]+=1
        if all(A[e]==pm(sum(e)) for e in F):
            B={e:-x if e in F else x for e,x in A.items()}
            change=(A[0,4]-A[1,4])*(A[2,4]-A[3,4])+4
            c2=triangle(mat(m,X,B))
            assert c-c2==2*change
            if c==c2:
                cnt+=1
                if example is None:
                    va,vb=(cycles(mat(m,X,U),m+k) for U in (A,B))
                    if va!=vb:
                        example=A,B,va,vb
    hist=Counter(map(len,groups.values()))
    h2=Counter(full.values())
    assert cnt==8
    if m==5:
        assert hist=={1:784,2:112,4:4} and h2=={1:896,2:56,4:4}
    else:
        assert hist=={1:896,2:64} and h2=={1:1008,2:8}
    for g in (groups.values() if m==6 else []):
        if len(g)==2:
            d=[(x-y)//2 for x,y in zip(*g)]
            assert d==alt or d==[-a for a in alt]
    print("Fixed X, signed exterior assignments",2**len(E),"second stage",
          sorted(hist.items()),"both stages",sorted(Counter(full.values()).items()))
    assert example is not None
    A,B,va,vb=example
    print("Witness negative exterior edges",[e for e in E if A[e]<0],
          [e for e in E if B[e]<0])
    print("Signed sums 3 to",m+k,va[3:],vb[3:])
    if not quick or m==5:
        walsh_check(m,X,A,B,quick)

def local_forms(m):
    # Record the coordinates of (C.12) directly for one small block.
    # Change the first and second endpoint by masks P,Q.
    # The disjoint monomials must have exactly the same row space.
    counts=Counter()
    for P in range(1<<m):
        for Q in range(1<<m):
            a=[(p,q) for p in sorted({0,P}) for q in sorted({0,Q})]
            rows=[]
            mon=[]
            for J in range(1<<m):
                if J&~(P|Q):
                    continue
                for s in set((p^q)&J for p,q in a):
                    rows.append([pm((p&J).bit_count())*int(((p^q)&J)==s) for p,q in a])
                for D in range(1<<m):
                    if D&~J==0:
                        mon.append([pm(((p&(J-D))^(q&D)).bit_count()) for p,q in a])
            r=rank(rows)
            assert r==rank(mon)==rank(rows+mon)==len(a)-int(P==Q and P.bit_count()==1)
            counts[r]+=1
    print("Local change masks",(1<<m)**2,"ranks",sorted(counts.items()))


def energies(quick):
    # Check activation counts directly against all subsets.
    count=0
    for m in range(2,11 if quick else 15):
        for h in range(m//2+1):
            D=(1<<h)-1
            a=Counter()
            for s in range(1<<m):
                if s.bit_count()%4!=2:
                    continue
                t=s.bit_count()//2-1
                if (D&s).bit_count() in (t,t+2):
                    a[t]+=1
            for t in range(0,m//2,2):
                assert a[t]==comb(h,t)*comb(m-h,t+2)+comb(h,t+2)*comb(m-h,t)
                count+=1
    print("Activation counts",count)
    # Exact values of the first two raw moments, computed by
    # falling-factorial coefficients (no truncation of a Poisson tail).
    for lam in map(Fr,['1/4','1/2','1','2','3','4']):
        def pois(f):
            val=list(map(f,range(6)))
            x=[]
            while val:
                x.append(val[0])
                val=[b-a for a,b in zip(val,val[1:])]
            assert x[-1]==0
            return sum(t*lam**j/factorial(j) for j,t in enumerate(x))
        def comb2(z):
            return z*(z-1)//2
        EX=pois(lambda z:Fr(comb2(z),8))
        EQ=pois(lambda z:Fr(comb2(z)*(comb2(z)+7),64))
        assert EX==lam**2/16 and EQ-EX**2==lam**2/16+lam**3/64
        print("lambda",lam,"mean",EX,"variance",EQ-EX**2)


def game():
    # Any fixed number of altered edges with one endpoint-pair chosen.
    # Alternating four-edge rectangles use 2 out of the 16 signings.
    for z in range(2,5):
        m=comb(z,2)
        a=Counter()
        for spec in product(range(16),repeat=m) if z<4 else product(range(2),repeat=m):
            r=sum(x in (6,9) for x in spec) if z<4 else sum(spec)
            a[r]+=1 if z<4 else 2**r*14**(m-r)
        assert all(a[j]==comb(m,j)*2**j*14**(m-j) for j in range(m+1))
        print("z",z,"counts by number of alternating rectangles",sorted(a.items()))


if __name__=="__main__":
    parser=ArgumentParser()
    parser.add_argument("--quick",action="store_true")
    o=parser.parse_args()
    witness(o.quick,5)
    witness(o.quick,6)
    local_forms(2 if o.quick else 4)
    energies(o.quick)
    game()
    print("PASS")
