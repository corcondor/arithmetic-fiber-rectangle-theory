"""Cross-checks for joint_bits.tex and the finite law. Use Python 3.10+."""
from collections import Counter
from itertools import combinations, permutations
from math import comb, factorial, perm
from pathlib import Path
from random import Random

if not __debug__:
    raise RuntimeError("Assertions are part of the checks")

def v(a):
    assert a
    return (a & -a).bit_length()-1

def red(rows,h,w):
    """Streaming elimination over Z/(2^h), retaining all pivot annihilators."""
    M=1<<h
    base={}
    for row in rows:
        a=[x%M for x in row]
        assert len(a)==w
        for j in range(w):
            if not a[j]: continue
            if j not in base or v(a[j])<v(base[j][j]):
                c=pow(a[j]>>v(a[j]),-1,M)
                row=[x*c%M for x in a]
                if j in base:
                    a=base[j]
                else:
                    # A zero leading entry may leave a nonzero tail.
                    a=[x*(M//row[j])%M for x in row]
                base[j]=row
            b=base[j]
            assert a[j]%b[j]==0
            t=a[j]//b[j]
            a=[(x-t*y)%M for x,y in zip(a,b)]
        assert not any(a)
    return [h-v(base[j][j]) if j in base else 0 for j in range(w)]

def integral_rows(n):
    for r in range(2,n+1):
        for p in range(1,1+r//2):
            yield [0 if j<r else (1<<(r-2))*comb(n-r,j-r)*factorial(j-r+p-1)
                   for j in range(3,n+1)]
    for i in range(3,n+1):
        yield [(1<<(j-1)) if j==i else 0 for j in range(3,n+1)]

def direct(n):
    # Walsh transform on all edge signings normalized by switching at vertex 0.
    e={uv:1<<i for i,uv in enumerate(combinations(range(1,n),2))}
    N=1<<len(e)
    coords=[]
    for j in range(3,n+1):
        a=[0]*N
        for S in combinations(range(n),j):
            for P in permutations(S[1:]):
                if P[0]>P[-1]: continue
                w=S[:1]+P
                mask=sum(e.get((min(x,y),max(x,y)),0) for x,y in zip(w,w[1:]+w[:1]))
                a[mask]+=1
        total=sum(a)
        assert total==perm(n,j)//(2*j)
        for k in range(len(e)):
            for i in range(N):
                if (i>>k)&1: continue
                b=i+(1<<k)
                a[i],a[b]=a[i]+a[b],a[i]-a[b]
        coords.append([(total-z)//2 for z in a])
    return list(zip(*coords))

def interval(start,m):
    # Literal prefix columns. No transfer relations or polynomial states.
    W=[t.bit_count() for t in range(start,start+m)]
    h=max(W)
    rows=[]
    # v2((2h)!) >= h.
    for a in range(m):
        for j in range(2*h):
            rows.append([(1<<(h-W[a]))*(i**j) if i<=a else 0 for i in range(m)])
    return sum(red(rows,h,m))-sum(W)

def small_blocks():
    ex=[int(x.split()[2]) for x in Path(__file__).with_name('block_excess.txt').read_text().splitlines()[2:]]
    for k in range(1,8):
        assert interval(0,1<<k)==ex[k-1]
    cases=0
    for n in range(1,22):
        for start in (0,1,5,12,29,55,119,253):
            z=interval(start,n)
            if n==1:
                assert z==0
                continue
            k=(n-1).bit_length()
            for m in set((1,n//2,n-1)):
                change=z-interval(start,m)-interval(start+m,n-m)
                assert 0<=change<=2*k*k
                cases+=1
    print("Direct powers through 128 positions. Adjacent-interval tests",cases)
    print("First seven excesses",*ex[:7])

def scaled_check(n,h):
    # In the first h-1 positions, compare factorial units and prefix powers.
    w=h-1
    A=list(integral_rows(n))
    B=[]
    for r in range(2,h+2):
        for p in range(1,1+r//2):
            B.append([0 if j<r else (1<<(r-2))*perm(n-r,j-r)*(n-j)**(p-1)
                      for j in range(3,h+2)])
    f=[row[:w] for row in A]
    # A contains the cycle columns as well. The monomial columns need none.
    x=red(f,h,w)
    assert x==red(B,h,w)==red(B+f,h,w)
    assert sum(x)>=comb(h,2)
    assert sum(x)<=comb(h,2)+interval(n-h-1,h-1)+1

def compare_graphs():
    for n in range(3,8):
        a=direct(n)
        c=list(integral_rows(n))
        for h in range(1,n):
            assert red(c,h,n-2)==red(a,h,n-2)==red(a+c,h,n-2)
        print("n",n,"normalized",len(a),"distinct",len(set(a)),
              "linear bits at h=n-1",sum(red(c,n-1,n-2)))
    for n in range(4,27):
        for h in set((2,3,n//2,n-1)):
            scaled_check(n,h)
    print("Scaled monomial coordinates agree with all forest and cycle columns through n=26.")


def diff(n,b,j):
    return b[j]-(n-j+1)*b[j-1]

def second(n,b,j):
    return diff(n,b,j)-(n-j+1)*diff(n,b,j-1)

def final(n,b,j):
    t=n-j
    d=8-t%8
    return (second(n,b,j)-(d+1)*perm(t+d,d)*second(n,b,j-d)
            +d*perm(t+d+1,d+1)*second(n,b,j-d-1))

def base(j,n):
    return j-2-int((n-j)%2==0)

def baseline67(n,h):
    # Four early positions. The first has step 1 if n is odd.
    a=[int(n%2==0),2,3,3+n%2]
    a += [base(j,n) for j in range(7,16)]
    # The two linked positions share one additional bit.
    if n%8==6: a[13-3]-=1
    if n%8==7: a[14-3]-=1
    if n%8==0: a[15-3]-=1
    a += [base(j,n)-int((n-j)%8<2) for j in range(16,h+5)]
    return sum(max(0,h-x) for x in a)

def digit_rule(n,b):
    assert n>=7
    u=b[3]%2
    assert n%2 or not u
    x=diff(n,b,4)
    y=diff(n,b,5)
    assert x%4==y%4==0
    m2=(b[3]-(n-2)*u)//2%2 if n%2 else 0
    assert (y+4*(n-4)*m2)%8==0
    assert (diff(n,b,6)+4*(n-5)*(n-4)*m2)%(8<<(n%2))==0
    m3=(x//4+(1+u)*m2)%2
    m4=((y//4)*(y//4-1)//2+u*(x//4)+(n-3)//2*m2)%2
    free={}
    for j in range(7,min(n+1,16)):
        s=base(j,n)
        z=second(n,b,j)
        r=j-6 if (n-j)%8==1 else j-7 if (n-j)%8==0 else 0
        if r<6:
            assert z%(1<<s)==0
            continue
        assert z%(1<<(s-1))==0
        bit=(z>>(s-1))&1
        if r==6:
            assert n%8==5 and bit==m3
        elif r==7:
            assert n%8==6 and bit==free.setdefault(7,bit)
        elif r==8:
            assert n%8==7
            bit^=m4*int(j==14)
            assert bit==free.setdefault(8,bit)
        else:
            assert r==9 and n%8==0 and j==15
    for j in range(16,n+1):
        s=base(j,n)-int((n-j)%8<=1)
        assert final(n,b,j)%(1<<min(67,s))==0,(n,j,s)

def direct_b(n,edges):
    """Distinct-vertex signed paths by used set, with the start fixed at the smallest vertex."""
    adj=[0]*n
    for a,b in edges:
        adj[a]|=1<<b
        adj[b]|=1<<a
    sums=[0]*(n+1)
    for x in range(n-2):
        stride=1<<(x+1)
        mask=((1<<n)-1)^(stride-1)
        dp={(0,x):1}
        for length in range(2,n-x+1):
            out=Counter()
            for (S,last),w in dp.items():
                if not w: continue
                free=mask^S
                while free:
                    m=free&-free;free^=m
                    out[S|m,m.bit_length()-1]+=(-w if adj[last]&m else w)
            if length>=3:
                sums[length]+=sum(-w if adj[last]&(1<<x) else w for (_,last),w in out.items())
            dp=out
    return [0]*3+[(perm(n,j)//j-sums[j])//4 for j in range(3,n+1)]

def records(n,P,Z=None):
    Z=Z or {}
    z=[0]*(n+1)
    for j in range(3,n+1):
        z[j]=(-2)**(j-1)*Z.get(j,0)
    for (i,p),a in P.items():
        if i==0 or not a:continue
        r=i+p
        for j in range(max(3,r),n+1):
            z[j]+=(-1)**(i-1)*(1<<(r-2))*comb(n-r,j-r)*factorial(j-i-1)*a
    return z

def guard():
    # Lower bound for every p>=5 column, all n. For a longer tail see the proof.
    low=[]
    count=0
    s=int.bit_count
    for j in range(16,73):
        for r in range(10,j+1):
            for p in range(5,r//2+1):
                a=j-r
                for b in range(8):
                    d=8-b
                    def f(y):
                        return 0 if y<0 else comb(y+p-3,p-3)
                    x=factorial(p-1)*(f(a)-(d+1)*f(a-d)+d*f(a-d-1))
                    count+=1
                    if not x: continue
                    bound=j-2+s(b)-s(b+a)+v(x)
                    required=j-2-int(b%2==0)-int(b<2)
                    assert bound>=min(67,required)
                    if bound<required:
                        low.append((j,r,p,b,bound))
    print("High path counts checked:",count,"first failures without the cap",low)
    assert low[0]==(70,10,5,3,67)
    for n in (73,137,201):
        P={(i,i):comb(5,i) for i in range(6)}
        b=records(n,P)
        digit_rule(n,b)
        assert final(n,b,70)==(1<<8)*360*perm(n-10,60)
        assert v(final(n,b,70))==67
    print("Five disjoint negative edges at n=73, 137, 201: valuation 67 at length 70.")

def sample_counts():
    rng=Random(110229)
    count=0
    for b in direct(7):
        digit_rule(7,[0]*3+list(b))
    print("Low positions checked on all 32768 normalized signings of K7.")
    for n in range(7,16):
        pairs=list(combinations(range(n),2))
        for _ in range(1+(n<13)*2):
            edges=rng.sample(pairs,rng.randrange(3,len(pairs)-2))
            b=direct_b(n,edges)
            digit_rule(n,b)
            count+=1
    print("Direct signed cycle checks",count)
    print("h, log2 number of records for n mod 8 = 0 through 7")
    for h in list(range(1,16))+[16,20,32,48,64,67]:
        a=[baseline67(128+i,h) for i in range(8)]
        print(h,*a)
        if h<=9:
            for i,z in enumerate(a):
                assert z==[[0,1,3,7,11,17,23,31,39],[1,2,4,7,12,17,24,31,40]][i%2][h-1]

def tree(i,p):
    assert 1<=p and 2*p-1<=i
    if p==1:
        return [(x,x+1) for x in range(i)]
    F=[(x,x+1) for x in range(p-2)]
    for v in range(p-1):
        F.append((v,p-1+v))
    F.extend([(0,2*p-2),(p-2,2*p-1)])
    F += [(j,j+1) for j in range(2*p-1,i)]
    return F

def shapes(E):
    P=Counter()
    for m in range(1<<len(E)):
        n=max(max(e) for e in E)+1
        v=list(range(n))
        deg=[0]*n
        def find(x):
            while x!=v[x]:x=v[x]
            return x
        for i,(a,b) in enumerate(E):
            if not m>>i&1:continue
            deg[a]+=1;deg[b]+=1
            if max(deg[a],deg[b])>2 or find(a)==find(b):break
            v[find(a)]=find(b)
        else:
            components=sum(x>0 for x in deg)-m.bit_count()
            P[m.bit_count(),components]+=1
    return P

def mul(A,B,r):
    C=Counter()
    for (i,j),x in A.items():
        if x:
            for (k,l),y in B.items():
                if i+k<=r:C[i+k,j+l]+=x*y
    return C

def inv(A,r):
    U=Counter({(0,0):1})
    B=U.copy();B.subtract(A)
    C=U
    for _ in range(r):
        C=mul(B,C,r);C[0,0]+=1
    return C


def mixed(E,r):
    # Compute the alternating product by forming numerator and denominator first.
    num=Counter({(0,0):1});den=num.copy()
    for m in range(1,1<<len(E)):
        F=[e for i,e in enumerate(E) if m>>i&1]
        c=shapes(F)
        if len(E)-len(F) & 1:
            den=mul(den,c,r)
        else:
            num=mul(num,c,r)
    return mul(num,inv(den,r),r)

def power(A,e,r):
    if e<0: return power(inv(A,r),-e,r)
    B=Counter({(0,0):1})
    while e:
        if e%2: B=mul(B,A,r)
        A=mul(A,A,r)
        e//=2
    return B

def graph_sample(n,edges):
    # Truncate the auxiliary record by degree. Cycles are additive.
    z=Counter()
    for i in range(3,len(edges)+1):
        for F in combinations(edges,i):
            deg=Counter(v for e in F for v in e)
            if any(x!=2 for x in deg.values()):continue
            s={F[0][0]}
            for _ in range(i):
                for a,b in F:
                    if a in s or b in s:s.update((a,b))
            if len(s)==i:z[i]+=1
    return shapes(edges),z

def tree_checks():
    dmax=7
    table={}
    for i in range(1,dmax+1):
        for p in range(1,(i+1)//2+1):
            d=tree(i,p)
            assert len(d)==i
            a=mixed(d,dmax)
            table[i,p]=a
            assert a[i,p]==(-3)**(p-1)
            assert all(j>=i and j+q>=i+p for (j,q),x in a.items() if j and x)
    print("Mixed forest terms",len(table),"trees through seven edges")
    assert table[4,2][4,3]==5 and table[6,3][6,4]==-21
    C=mixed([(x,(x+1)%5) for x in range(5)],7)
    assert C[5,4]==-15 and C[5,2]==-10
    assert table[5,1][5,2]==-4 and table[5,1][5,4]%2==0
    rows=[(table[4,2],4),(table[6,3],6),(C,5),(table[5,1],5)]
    assert [[a[i,q] for q in range(2,5)] for a,i in rows]==[[-3,5,-2],[0,9,-21],[-10,20,-15],[-4,6,-4]]
    print("P43",table[4,2][4,3],"P64",table[6,3][6,4],"C5 P54",C[5,4])
    # In the n=0 mod 8 case, first cancel positions 5 and 6, then
    # position 7. This leaves position 8 fixed modulo 64.
    ncases=0
    for n in range(16,97,8):
        for count in range(7):
            X,Z=graph_sample(n,tree(count,1)) if count else (Counter({(0,0):1}),Counter())
            old=records(n,X,Z)
            A=mul(C,power(table[4,1],2,7),7)
            A=mul(A,power(table[5,1],n-11,7),7)
            W=Z.copy(); W[5]+=1
            Y=mul(X,A,7)
            a=records(n,Y,W)
            assert a[:7]==old[:7] and (a[7]-old[7])%64==0
            B=mul(Y,power(table[6,1],(a[7]-old[7])//32,7),7)
            b=records(n,B,W)
            assert b[:8]==old[:8] and (b[8]-old[8])%64==0
            assert (B[5,4]-X[5,4])%2==1
            # The truncated series is sufficient through length eight.
            ncases+=1
    print("C5 adjustments verified through the first eight positions:",ncases)
    return table,C

def check_entropy_rows():
    # An earlier set of columns can contribute through a polynomial at the cut.
    for h in (256,257,511,512,513,999,1024,1025,12345,100000):
        k=(2*h+5).bit_length()
        D=2*k+4
        m=2*D
        L=1<<(m+D-1).bit_length()
        if 2*L>h: continue
        for n in range(h+1,h+1+2*L):
            R=m+D+(n-(m+D)-(L-1))%L
            assert m+D<=R<2*L and (n-R)%L==L-1
            assert all((n-r).bit_count()<=(n-R).bit_count()+1 for r in range(2,R))
    print("Dyadic cut and transfer across the short initial interval verified.")

def sample_forests():
    rng=Random(12439)
    cases=0
    for n in list(range(7,25))+[34,65,73,78,95,127,128,129,137,252]:
        for _ in range(4):
            a=list(combinations(range(n),2))
            edges=rng.sample(a,rng.randint(4,min(11,n)))
            P,Z=graph_sample(n,edges)
            b=records(n,P,Z)
            digit_rule(n,b)
            if n<=12: assert b==direct_b(n,edges)
            cases+=1
    print("Sparse negative-edge sets checked at 7 to 252 vertices:",cases)


def tree_key(F):
    n=len(F)+1
    adj=[[] for _ in range(n)]
    for x,y in F:
        adj[x].append(y)
        adj[y].append(x)
    def rooted(x,parent):
        return tuple(sorted(rooted(y,x) for y in adj[x] if y!=parent))
    return min(rooted(x,-1) for x in range(n))

def all_trees():
    # Every tree on i+1 vertices arises by adding a leaf to a tree on i vertices.
    records=[[]]
    count=0
    for i,num in enumerate([1,1,2,3,6,11,23],1):
        D={}
        for F in records:
            for x in range(i):
                H=F+[(x,i)]
                D[tree_key(H)]=H
        records=list(D.values())
        assert len(records)==num
        for T in records:
            A=mixed(T,i)
            Q=Counter({1:1})
            for d in Counter(v for e in T for v in e).values():
                U=Counter()
                for k in range(d//2+1):
                    b=d-k-1
                    c=factorial(d)//(2**k*factorial(k)*factorial(d-2*k))
                    for j,w in Q.items():
                        U[j+b]+=w*c*(-1)**b*factorial(b)
                Q=U
            assert all(A[i,j]==Q[j] for j in range(i+1))
            count+=1
    print("Tree coefficient product checked on all",count,"unlabelled trees with 1 to 7 edges.")

def purity():
    # Compare elementary character projection with a direct collision count.
    from fractions import Fraction
    for n in range(4,7):
        R=direct(n)
        for h in range(1,5):
            M=1<<h
            C=Counter(tuple(u%M for u in a) for a in R)
            states=list(C)
            P=sum(Fraction(c,len(R))**2 for c in C.values())
            # Finite character sum evaluated exactly with z^(M/2)=-1.
            def delta(a,b):
                for u,w in zip(a,b):
                    A=Counter((k*(u-w))%M for k in range(M))
                    assert all(A[j]==A[j+M//2] for j in range(1,M//2))
                    if A[0]-A[M//2]!=M:return 0
                return 1
            proj=sum(Fraction(C[u]*C[w],len(R)**2)*delta(u,w)
                     for u in states for w in states)
            assert proj==P
            second=-sum(Fraction(C[u]*C[w],len(R)**2)*(int(u==w)-proj)**2
                        for u in states for w in states)
            assert second==-P*(1-P)
    print("Purity, character projector and second-order coefficient agree in 12 cases.")

if __name__=='__main__':
    compare_graphs()
    small_blocks()
    all_trees()
    purity()
    check_entropy_rows()
    tree_checks()
    sample_forests()
    guard()
    sample_counts()
