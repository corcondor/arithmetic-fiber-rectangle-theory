"""The parity switch on nine vertices.  No data files or external packages.
This file is also an exact certificate for the small contraction in Section 28AG.
"""
from collections import Counter
from itertools import combinations, product, permutations
from math import prod
from random import Random
import sys
from cover import direct
from ports import signs
from ports_response import forest_weight

if not __debug__:
    raise RuntimeError("Run without -O")

def co(i,k):
    return (-1)**((i>>k)&1)

def parity_matrix():
    # Vertices 0..3 carry two bits, 4..5 and 6..7 carry one bit each.
    # D=8 is the original singleton, J=9 the additional singleton.
    col = [0]*4+[1,1,2,2,3,4]
    blocks = [[] for _ in range(8)]
    for i in range(4):
        a,b = co(i,0),co(i,1)
        for j in range(2):
            blocks[0].append((i,j+4,a*co(j,0)))
            blocks[1].append((i,j+6,b*co(j,0)))
        for k in range(2):
            blocks[2+3*k].append((i,8+k,a*b))
    for j in range(2):
        for k in range(2):
            blocks[3+3*k].append((j+4,8+k,co(j,0)))
            blocks[4+3*k].append((j+6,8+k,co(j,0)))
    rows = []
    for split in [-1,1,2]:
        h = [(0,1) if c==split else (1,0) for c in col]
        row = []
        for pos in [2,3,4]:
            q = blocks[:5]
            q[pos] = blocks[pos+3]
            s = 0
            for items in product(*q):
                s += prod(v for x,y,v in items)*forest_weight([(x,y) for x,y,v in items],h)
            row.append(s)
        rows.append(row)
    print("degree-five terms",rows)
    assert rows==[[64,0,0],[64,0,-128],[64,-128,0]]

def gadget(signs6,which=0):
    # Six freely chosen signs. Last three apply to B, C and B x C.
    def val(i,j):
        if i<4:
            if j<4: return signs6[(i^j)-1]
            if j<6: return co(i,0)*co(j,0)
            if j<8: return co(i,1)*co(j,0)
            return (-1)**(which==1)*co(i,0)*co(i,1)
        if i<6:
            if j<6: return signs6[3]
            if j<8: return signs6[5]
            return (-1)**(which==2)*co(i,0)
        if j<8: return signs6[4]
        return (-1)**(which==3)*co(i,0)
    return {(i,j) for i,j in combinations(range(9),2) if val(i,j)<0}

def outside(u,G,mask):
    c = [0]*4+[1,1,2,2,3]
    m = set(G)
    for j in range(9,9+u):
        for i in range(j):
            k = c[i] if i<9 else i-5
            if mask>>k&1:
                m.add((i,j))
        mask >>= j-5
    assert mask==0
    return m

def vector(A):
    # This list is unchanged by all switchings and relabellings.
    n = len(A)
    b = [[sum(A[i][j]*A[j][k]*A[k][i]<0 for k in range(n))
          for j in range(n)] for i in range(n)]
    return sorted(tuple(sorted(z)) for z in b)

def isomorphic(A,B):
    # Signed complete graphs are switching isomorphic iff the triangle signs match.
    n = len(A)
    def counts(G):
        return [[sum(G[i][j]*G[j][k]*G[k][i]<0 for k in range(n))
                 for j in range(n)] for i in range(n)]
    a,b = counts(A),counts(B)
    candidates = [[j for j in range(n) if sorted(a[i])==sorted(b[j])] for i in range(n)]
    order = sorted(range(n),key=lambda i:len(candidates[i]))
    def search(p):
        d = len(p)
        if d==n:
            return True
        x = order[d]
        for y in candidates[x]:
            if y in p or any(a[x][order[i]]!=b[y][p[i]] for i in range(d)):
                continue
            if d>=2:
                i,j = order[0],p[0]
                if any(A[x][i]*A[i][u]*A[u][x]!=B[y][j]*B[j][w]*B[w][y]
                       for u,w in zip(order[1:d],p[1:])):
                    continue
            if search(p+[y]):
                return True
        return False
    return search([])


def cubes(A):
    n = len(A)
    c = [[sum(A[i][j]*A[i][k]*A[j][k]<0 for k in range(n))
           for j in range(n)] for i in range(n)]
    e = tuple(sorted(c[i][j] for i,j in combinations(range(n),2)))
    v = tuple(sorted(sum(r)//2 for r in c))
    return (sum(x**3 for x in e),sum(x**3 for x in v),e,v)

def check_formula(Y):
    n = len(Y[0])
    h = sum(Y[0][w][8]*Y[0][w][0] for w in range(9,n))
    P = list(map(cubes,Y))
    for x in P[1:]:
        assert all(P[0][j]-x[j]==-24*h for j in (0,1))
        assert all((P[0][j]==x[j])==(h==0) for j in (2,3))
    return h

def extra(quick):
    s = (-1,)*6
    rand = Random(528170)
    total=ties=hidden=0
    first = {}
    for u in range(2,5 if quick else 11):
        for j in range(12 if quick else 90):
            r = rand.getrandbits(4*u+u*(u-1)//2)
            X = [signs(9+u,outside(u,gadget(s,b),r)) for b in (0,2)]
            if check_formula(X)==0:
                ties+=1
                if not isomorphic(*X):
                    hidden+=1
                    first.setdefault(u,r)
            total+=1
    print("cubes, extra tests, ties, nonisomorphic ties",total,ties,hidden)
    print("a representative mask at each size with such a tie",first)

def examples(quick):
    cases = list(product([-1,1],repeat=6))
    group = {}
    for s in cases:
        X = [gadget(s,b) for b in range(4)]
        A = [signs(9,x) for x in X]
        assert all(isomorphic(A[0],Y) for Y in A[1:])
        for u in (0,1):
            for mask in range(1<<(u*4)):
                Y = [outside(u,x,mask) for x in X]
                R = [signs(9+u,y) for y in Y]
                assert abs(check_formula(R))==u
                ok = isomorphic(R[0],R[2])
                if u:
                    group[ok] = 1+group.get(ok,0)
                if not ok and not hasattr(examples,"hit"):
                    examples.hit = True
                    print("first distinct pair at",9+u,"internal",s,"interface",mask)
                    print("negative edges",sorted(Y[0]),sorted(Y[2]))
                    assert sorted(Y[0]^Y[2])==[(4,8),(5,8)]
                    values = [direct(9+u,y) for y in Y]
                    assert all(v==values[0] for v in values)
                    print("common negative cycle vector",values[0])
                if not u:
                    assert ok
    print("with one exterior vertex, switching isomorphic?",group)
    assert group=={False:1024}
    rand = Random(22232026)
    t = 0
    for u in range(1,3 if quick else 5):
        for j in range(2 if quick else 10):
            s = rand.choice(cases)
            mask = rand.getrandbits(4*u+u*(u-1)//2)
            Y = [outside(u,gadget(s,b),mask) for b in range(4)]
            X = [signs(9+u,y) for y in Y]
            check_formula(X)
            assert all(isomorphic(X[1],A) for A in X[2:])
            values = [direct(9+u,y) for y in Y[:2]]
            assert values[0]==values[1]
            if not isomorphic(X[0],X[1]):
                t += 1
    print("random comparisons, distinct",t)


def minimal():
    s = (-1,)*6
    def neg(nminus,b):
        return gadget(s,b) | {(8,i+9) for i in range(nminus)}
    def twins(A):
        return sorted((i,j) for i,j in combinations(range(len(A)),2)
            if len({A[i][k]*A[j][k] for k in range(len(A)) if i!=k!=j})==1)
    for b in (0,2):
        A = signs(9,gadget(s,b))
        assert not twins(A)
        for i in range(9):
            assert {A[i][k] for k in range(8) if k!=i}=={-1,1}
    for t in range(1,25):
        n = t+9
        a = 0 if t%2==0 else t//2
        E,F = neg(a,0),neg(a,2)
        X = E ^ ({(8,9+a)} if t%2 else {(4,8),(5,8)})
        A,B,C = [signs(n,Y) for Y in (E,F,X)]
        assert check_formula([A,B])==t-2*a
        for Y in (A,B):
            assert twins(Y)==[(i,j) for i,j in combinations(range(9,n),2)
                                if (i<9+a)==(j<9+a)]
        if t%2:
            # Flip d by switching and translate the second coordinate on A and C.
            order = [2,3,0,1,4,5,7,6,8]+list(range(n-1,8,-1))
            assert all(C[order[i]][order[j]]*(-1 if i==8 or j==8 else 1)==B[i][j]
                       for i,j in combinations(range(n),2))
        else:
            assert B==C
        if t in (1,3):
            print("reduced example n",n,"different triangle profiles?",vector(A)!=vector(B))
            assert not isomorphic(A,B)
            if vector(A)==vector(B):
                print("negative edges",sorted(E),sorted(F))
        if t<=4:
            assert direct(n,E)==direct(n,X)
            print("n",n,"changed",sorted(E^X),"same vector",direct(n,E))
    print("twin classes on the exterior by sign and flip maps checked through 33 vertices")

if __name__=="__main__":
    minimal()
    parity_matrix()
    examples("--quick" in sys.argv)
    extra("--quick" in sys.argv)
    print("PASS")
