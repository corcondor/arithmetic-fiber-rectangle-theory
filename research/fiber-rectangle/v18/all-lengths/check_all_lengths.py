"""Exact finite checks for the all-length note. Python 3.10+, standard library."""
from itertools import combinations,product
from math import comb,factorial
from random import Random
from collections import Counter

def edge(i,j):
    return (i,j) if i<j else (j,i)

def direct(n,E):
    """Count sign products by directed simple paths rooted at the least vertex.
    State (mask,i) stores an integer signed sum, not a number of negative paths.
    """
    S=[[1-2*(edge(i,j) in E) for j in range(n)] for i in range(n)]
    sums=[0]*(n+1)
    for r in range(n-2):
        m=n-1-r
        dp=[[0]*m for _ in range(1<<m)]
        for i in range(m): dp[1<<i][i]=S[r][i+r+1]
        for v in range(1,1<<m):
            l=v.bit_count()+1
            for i,z in enumerate(dp[v]):
                if not z:continue
                row=S[i+r+1]
                if l>=3:sums[l]+=z*row[r]
                u=(1<<m)-1-v
                while u:
                    b=u&-u
                    j=b.bit_length()-1
                    dp[v|b][j]+=z*row[j+1+r]
                    u-=b
    def value(j):
        t=comb(n,j)*factorial(j-1)-sums[j]
        assert t%4==0 and t>=0
        return t//4
    return {j:value(j) for j in range(3,n+1)}

def board(h,M,r=0):
    q=h*h
    E={(i,j) for i,j in combinations(range(q),2) if i//h==j//h or i%h==j%h}
    return E|{(i,q) for i in range(q) if M[i]}

def is_balanced(h,M):
    return all(sum(M[i*h:i*h+h])==sum(M[i::h])==h//2 for i in range(h))

def odd_count(h,M):
    return sum((M[a*h+c]^M[a*h+d]^M[b*h+c]^M[b*h+d])
               for a,b in combinations(range(h),2) for c,d in combinations(range(h),2))

def test_rook():
    h=4;q=h*h;n=q+1
    M=[int((i//h<h//2)^(i%h<h//2)) for i in range(q)]
    M2=M.copy()
    for a,b in product([0,2],repeat=2):M2[a*h+b]^=1
    data=[]
    for A in (M,M2):
        assert is_balanced(h,A)
        E=board(h,A)
        def tri(i,j,k):return (edge(i,j) in E)^(edge(i,k) in E)^(edge(j,k) in E)
        d={(i,j):sum(tri(i,j,k) for k in range(n) if k!=i and k!=j)
           for i,j in combinations(range(n),2)}
        assert {p for p in d if d[p]==6}=={(i,q) for i in range(q)}
        g={(i,j) for i,j in combinations(range(q),2) if tri(i,j,q)}
        C=sum(all(e in g for e in combinations(V,2)) for V in combinations(range(q),4))
        data.append((odd_count(h,A),C,direct(n,E)))
        print('K17 rows:', [''.join(map(str,A[i:i+h])) for i in range(0,q,h)])
        print('odd rectangles, K4 in base graph, vector:',data[-1][:2],tuple(data[-1][2].values()))
    assert data[0][:2]==(0,8) and data[1][:2]==(16,0)
    assert data[0][2]==data[1][2]

def test_interpolation():
    rng=Random(20261228)
    ct=0
    for n in range(6,15):
        for k in range(1,(n-1)//3+1):
            for _ in range(4):
                E={(i,j) for i,j in combinations(range(n),2) if i<k and rng.randrange(2)}
                b=direct(n,E)
                seq=[factorial(n-j)*b[j] for j in range(2*k+1,3*k+1)]
                for j in range(3*k+1,n+1):
                    seq.append(sum((-1)**(i+1)*comb(k,i)*seq[-i] for i in range(1,k+1)))
                    assert seq[-1]==factorial(n-j)*b[j]
                for j in range(2*k+1,n+1):assert b[j]%factorial(j-2*k-1)==0
                ct+=1
    print('tail recurrence and divisibility checked on',ct,'signings for n=6..14')

def tile_graph(w):
    """Four rows, four fixed extra vertices and len(w) variable vertices."""
    h=4
    return {(x,h+j) for x in range(h) for j,(lam,bit) in
            enumerate([(0,0),(0,0),(1,0),(2,0)]+[(3,int(b)) for b in w])
            if ((x&lam).bit_count()+bit)%2}

def test_tiles():
    base,flip=[direct(9,tile_graph(w)) for w in ('0','1')]
    assert tuple(flip[j]-base[j] for j in range(3,10))==(0,0,0,-48,-96,96,384)
    assert base[6]-flip[6]==48
    print('one tile b3..b9:',tuple(base.values()),tuple(flip.values()))
    # A second block is needed to test the contributions of cycles outside one tile.
    for w in ('00','01','10','11'):
        print('two tiles sharing four rows',w,tuple(direct(10,tile_graph(w)).values()))

def test_bounds():
    h=17
    cost=4*(h+1)**2*factorial(h)**2*(h*h+1)*(h**3//2+1)
    assert 2**(2*h*h-(h+1)**2)>cost**2
    # Check the smooth bound with h^3/2+1 in the denominator and D_17 > 1.45.
    smooth=2*(h+1)**2*factorial(h)**2*(h*h+1)*(h**3+2)
    assert 20**2*2**(2*h*h-(h+1)**2)>(29*smooth)**2
    assert 2**(2*h-1)*h**14>(h+1)**18
    print('rook lower bound at h=17 and induction inequality PASS')
    for n,k in ((2500,25),(5000,46),(10000,86)):
        # Product of truncated coordinate ranges. No floating-point operations.
        Q=1
        for j in range(3,3*k+1):
            d=factorial(max(0,j-2*k-1))
            Q*=1+comb(n,j)*factorial(j-1)//(2*d)
        D=Q*factorial(n)*2**(n-1)
        exponent=k*(n-k)-(D-1).bit_length()
        print('cover n,k',n,k,'certified log2 M_n >=',exponent)
def test_opposite():
    # Ordinary 0..3, positive/negative triples 4..6 / 7..9, z=10, anchors 11,12.
    values=[]
    for state in range(2):
        E=set()
        for side in [0,1]:
            for lam in (1,2,3):
                y=3+3*side+lam
                if side:E.add((y,10))
                for x in range(4):
                    if (state^side^((lam&x).bit_count()%2)): E.add((x,y))
        zero=[]
        for i,j in combinations(range(13),2):
            if all(not ((edge(i,j) in E)^(edge(i,x) in E)^(edge(j,x) in E))
                   for x in range(13) if x!=i and x!=j): zero.append((i,j))
        assert zero==([(0,10),(11,12)] if not state else [(11,12)])
        def sub(side):
            v=[0,1,2,3]+[4+3*side+i for i in range(3)]+[11,12]
            return direct(9,{(a,b) for a,b in combinations(range(9),2) if edge(v[a],v[b]) in E})
        b=direct(13,E)
        A=sub(0); B=sub(1)
        assert A[6]-B[6]==48*(-1)**state
        values.append((b,A,B))
        print('K13 sign',(-1)**state,'zero-triangle pairs',zero,'tile b6',A[6],B[6])
        print('K13 b3..b13',tuple(b.values()))
    assert values[0]==(values[1][0],values[1][2],values[1][1])

def test_random_support():
    # Independent check of multiplicities from the support of random edges.
    for n,k in [(8,2),(9,3)]:
        N=n-k
        for j in range(3,n+1):
            C=Counter()
            from itertools import permutations
            for V in combinations(range(n),j):
                for T in permutations(V[1:]):
                    if T[0]>T[-1]:continue
                    W=(V[0],)+T+(V[0],)
                    H=frozenset(edge(x,y) for x,y in zip(W,W[1:]) if min(x,y)<k)
                    C[H]+=1
            assert sum(C.values())==comb(n,j)*factorial(j-1)//2
            for H,actual in C.items():
                if not H:continue
                v={x for e in H for x in e}
                a=sum(x<k for x in v); b=len(v)-a; s=len(H); p=len(v)-s
                if p==0:assert actual==1 and s==j
                else:
                    assert p<=a<=k and s<=2*k
                    assert actual==2**(p-1)*factorial(j-s-1)*comb(N-b,j-s-p)
    print('support multiplicities by explicit cycle enumeration for (8,2),(9,3) PASS')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with assertions enabled')
    test_opposite()
    test_random_support()
    test_rook()
    test_interpolation()
    test_tiles()
    test_bounds()
    print('PASS')
