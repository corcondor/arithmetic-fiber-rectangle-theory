"""Independent checks for Sections 24.16--24.19. Requires Python 3.10+.

No path-forest expansion is used in the cycle count. The permanent range
argument adapts Y. Shitov, The range of 0-1 permanents (2025), Sections 4--7.
"""
from argparse import ArgumentParser
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, factorial, gcd, prod, perm
from random import Random
from fractions import Fraction

if not __debug__:
    raise RuntimeError("run without -O")


def matchings(k):
    bits={e:1<<i for i,e in enumerate(combinations(range(2*k),2))}

    def gen(vertices):
        if not vertices:
            yield 0
            return
        a=vertices[0]
        for i,b in enumerate(vertices[1:],1):
            for r in gen(vertices[1:i]+vertices[i+1:]):
                yield r|bits[a,b]
    return bits,list(gen(tuple(range(2*k))))


def verify(n,k,vals,pm):
    assert len(vals)==n-2*k
    target=pm*(-4)**(k-1)*factorial(n-2*k)
    terms=[factorial(n-2*k-1-i)*v for i,v in enumerate(vals)]
    for i in range(k-1):
        terms=[y-x for x,y in zip(terms,terms[1:])]
    assert terms and all(v==factorial(k-1)*target for v in terms)
    if n>3*k:
        # Lagrange interpolation on some nonconsecutive lengths.
        for idx in combinations(range(len(vals)),k):
            def part(i):
                return Fraction(factorial(n-2*k-1-i)*vals[i],
                                prod(i-j for j in idx if j!=i))
            assert sum(map(part,idx))==target


def all_patterns(n,k):
    """Enumerate unoriented simple cycles, then apply the Walsh transform."""
    bits,pm=matchings(k)
    B=1<<len(bits)
    table=[]
    for j in range(2*k+1,n+1):
        a=[0]*B
        for v in combinations(range(n),j):
            for t in permutations(v[1:]):
                if t[0]>t[-1]:
                    continue
                c=(v[0],)+t
                mask=0
                for w in range(j):
                    z,y=c[w-1],c[w]
                    if max(z,y)<2*k:
                        mask|=bits[min(z,y),max(z,y)]
                a[mask]+=1
        total=perm(n,j)//(2*j)
        assert sum(a)==total
        step=1
        while step<B:
            for start in range(0,B,2*step):
                for u in range(start,start+step):
                    p,q=a[u],a[u+step]
                    a[u],a[u+step]=p+q,p-q
            step*=2
        assert all((total-z)%2==0 for z in a)
        table.append([(total-z)//2 for z in a])
    for x,vs in enumerate(zip(*table)):
        v=sum((r&x)==r for r in pm)
        verify(n,k,vs,v)
    print("all graphs on",2*k,"vertices, order",n,"patterns",B,"OK")


def pathdp(n,k,mask):
    """Signed simple paths, choosing the maximum vertex of each cycle."""
    bits,pm=matchings(k)
    mat=[[1]*n for _ in range(n)]
    for (u,v),z in bits.items():
        if z&mask:
            mat[u][v]=mat[v][u]=-1
    s=[0]*(n+1)
    for last in range(2*k,n):
        f=[[0]*last for _ in range(1<<last)]
        for m in range(1,1<<last):
            w=m.bit_count()+1
            u=m
            while u:
                a=(u&-u).bit_length()-1
                t=m^(1<<a)
                z=int(t==0)
                while t:
                    b=(t&-t).bit_length()-1
                    z+=f[m^(1<<a)][b]*mat[b][a]
                    t&=t-1
                f[m][a]=z
                if w>2*k:
                    s[w]+=z
                u&=u-1
    vals=[]
    for j in range(2*k+1,n+1):
        v,r=divmod(perm(n,j)//j-s[j],4)
        assert r==0
        vals.append(v)
    verify(n,k,vals,sum((r&mask)==r for r in pm))


def permanent(g):
    """Direct expansion along a sparse row. Works for nonnegative weights."""
    g=sorted(g,key=lambda r:sum(a!=0 for a in r))
    n=len(g)
    assert all(len(x)==n for x in g)
    @lru_cache(None)
    def f(used):
        if used==(1<<n)-1:
            return 1
        return sum(z*f(used|(1<<j)) for j,z in enumerate(g[used.bit_count()])
                   if z and not (used>>j)&1)
    return f(0)


def derangements(m):
    d=1
    for j in range(1,m+1):
        d=j*d+(-1)**j
    return d


def transpose(A):
    return list(map(list,zip(*A)))


def binary_row(A,index):
    row=A[index]
    b=max(0,(max(row)-1).bit_length())
    if not b:
        return A
    extra=[[0]*(len(A)+b) for _ in range(b+1)]
    for j,z in enumerate(row):
        extra[0][j]=int(z==1<<b)
        z-=extra[0][j]
        for i in range(b):
            extra[i+1][j]=(z>>i)&1
    for j in range(b):
        for i in range(j+2):
            extra[i][len(A)+j]=1
    return [v+[0]*b for i,v in enumerate(A) if i!=index]+extra


def matrix(m,x):
    t=len(x)
    dim=t*(m+2)+1
    A=[[0]*dim for _ in range(dim)]
    h=t*(m+1)
    for i,w in enumerate(x,1):
        off=(m+1)*(i-1)
        for r in range(m):
            for j in range(m+1):
                A[off+r][off+j]=int(j!=r)
        A[off+m][off+m-1:off+m+1]=[m*i,(m+1)*(t+1-i)]
        A[off+m][h+i-1]=1
        A[h][off+m]=(m+1)*(t+1)
        A[h+i][h+i-1]=1
        A[h+i][-1]=w
    return A


def check_matrix(m,x,binary):
    t=len(x)
    L=[(m+1)*(t+1)*derangements(m)+(-1)**(m+1)*i for i in range(t+1)]
    B=[prod(L[:i])*prod(L[i+1:]) for i in range(1,t+1)]
    for i,v in enumerate(B,1):
        assert gcd(L[i],v)<=factorial(i)*factorial(t-i)
    expected=sum(v*w for v,w in zip(x,B))
    A=matrix(m,x)
    assert permanent(A)==expected
    if binary:
        for i in range(t*(m+1),-1,-1):
            if max(A[i])>1:
                A=binary_row(A,i)
        q=t*(m+2)
        A=transpose(binary_row(transpose(A),q))
        assert all(z in (0,1) for r in A for z in r)
        assert permanent(A)==expected
    return expected


def main(quick):
    for n,k in [(3,1),(6,2),(7,2)]+([] if quick else [(8,2),(9,3)]):
        all_patterns(n,k)
    rng=Random(20261228)
    for n,k,reps in ([(10,3,4),(12,4,1)] if quick else
                     [(10,3,24),(12,3,12),(12,4,22),(13,4,10),(15,5,3)]):
        bits=comb(2*k,2)
        for mask in [0,(1<<bits)-1]+[rng.getrandbits(bits) for _ in range(reps)]:
            pathdp(n,k,mask)
        print("path DP",n,k,reps+2,"OK")
    for m,t in [(2,2),(3,2),(2,3),(4,2),(3,3)]:
        for _ in range(2 if quick else 6):
            x=tuple(rng.randrange(12) for i in range(t))
            check_matrix(m,x,True)
    print("weighted and binary permanent tests OK")
    for m,t in [(2,2),(3,2),(3,3)]+([] if quick else [(4,2),(4,3)]):
        b=(m+1)*(t+1)*derangements(m)
        sizes=[(b+(-1)**(m+1)*i)//factorial(t) for i in range(1,t+1)]
        assert min(sizes)>0
        L=[b+(-1)**(m+1)*i for i in range(t+1)]
        got=set()
        for x in product(*(range(s) for s in sizes)):
            z=sum(v*(prod(L)//L[j]) for j,v in enumerate(x,1))
            if len(got)==0 or min(sizes)<8:
                assert z==check_matrix(m,x,False)
            got.add(z)
        assert len(got)==prod(sizes)
        print("m",m,"t",t,"digit counts",sizes,"distinct",len(got))
    print("PASS")


if __name__=="__main__":
    parser=ArgumentParser()
    parser.add_argument("--quick",action="store_true")
    main(parser.parse_args().quick)
