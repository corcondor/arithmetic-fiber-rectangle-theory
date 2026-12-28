"""Independent simple-cycle counts by partitions of the cyclic positions.

Python 3.10+, NumPy. No use of the Walsh moment identities to count cycles.
"""
from collections import Counter
from functools import cache
from itertools import combinations, permutations
from math import factorial, prod
import numpy as np
from readout import basis, make, triangles


def relabel(word):
    seen = {}
    return tuple(seen.setdefault(i,len(seen)) for i in word)


@cache
def quotients(length):
    """Group by rotation and reversal; merge identical multigraphs."""
    weights = Counter()
    def visit(word):
        if len(word) < length:
            for u in range(max(word)+2):
                if u != word[-1]:
                    visit(word+(u,))
            return
        if word[-1] == word[0]:
            return
        code = min(relabel(L[i:]+L[:i]) for i in range(length)
                   for L in (word,word[::-1]))
        edges = tuple(sorted(tuple(sorted(e)) for e in zip(code,code[1:]+code[:1])))
        weights[edges] += prod((-1)**(k-1)*factorial(k-1)
                                for k in Counter(word).values())
    visit((0,))
    return weights


def hom(W, edges):
    """Eliminate vertices with at most two neighbors; slice a K4 if needed."""
    n = len(W)
    vertices = set(range(1+max(max(e) for e in edges)))
    unary = {v:np.ones(n,dtype=np.int64) for v in vertices}
    D = {e:(W if m%2 else W*W) for e,m in Counter(edges).items()}
    def fetch(u,v):
        return D[u,v] if u<v else D[v,u].T
    while len(vertices)>1:
        a = min(vertices,key=lambda v: sum(v in e for e in D))
        nbr = sorted(v for v in vertices if (a,v) in D or (v,a) in D)
        if len(nbr)>2:
            assert len(vertices)==4 and len(nbr)==3 and len(D)==6
            i,j,k = nbr
            res = 0
            for h in range(n):
                x = fetch(a,i)[h]*unary[i]
                y = fetch(a,j)[h]*unary[j]
                z = fetch(a,k)[h]*unary[k]
                R = (fetch(i,j)*y) @ fetch(j,k)
                res += int(unary[a][h]) * int(x @ ((R*fetch(i,k)) @ z))
            return res
        if len(nbr)==1:
            i, = nbr
            unary[i] *= fetch(i,a) @ unary[a]
        else:
            i,j = nbr
            g = (fetch(i,a)*unary[a]) @ fetch(a,j)
            D[i,j] = D.get((i,j),1)*g
        vertices.remove(a)
        for v in nbr:
            del D[min(a,v),max(a,v)]
    return int(unary[vertices.pop()].sum())


def signed(M,j):
    W = np.asarray(M,dtype=np.int64)
    assert len(M)**j < 2**63 and np.array_equal(W,W.T) and not W.diagonal().any()
    total = sum(mu*hom(W,e) for e,mu in quotients(j).items())
    assert total % (2*j) == 0
    return total//(2*j)


def direct(M,j):
    """Only for n<=9. Start and orientation are fixed."""
    value = 0
    for V in combinations(range(len(M)),j):
        for seq in permutations(V[1:]):
            if seq[0]<seq[-1]:
                value += prod(M[a][b] for a,b in zip((V[0],)+seq,seq+(V[0],)))
    return value


def compare(q,f,g,s,holes,limit=7):
    a,b = basis(q,f)
    x,y = basis(q,g)
    L = len(holes)
    c = s+1
    D = a-x+c*(b-y)
    u,v = make(q,f,s,holes), make(q,g,s,holes)
    assert sum(t*t for t in triangles(u)[0])-sum(t*t for t in triangles(v)[0]) == -3*q*D
    db = []
    for j in range(3,limit+1):
        d = signed(v,j)-signed(u,j)
        assert d%2==0
        db.append(d//2)
    print('q',q,'s',s,'missing',L,hex(f),hex(g),'delta A,B',a-x,b-y,'delta b',db, flush=True)
    assert db[:4]==[0,0,0,-6*q*D]
    assert db[4]==2*(q+c-6)*db[3]-6*q*(q*(1+c)-2*L)*(b-y)
    if limit >= 8:
        z,u = c+1,q+c-4
        d = Counter(v for edge in holes for v in edge)
        W = sum(v*(v-1) for v in d.values())
        P = 4*q-18+15*u-3*u*u+4*L
        R = q*z*(6-q-2*u-z)+(q+2*u-10)*2*L-W
        assert db[5]==6*q*(P*D+R*(b-y))
    return db


if __name__=='__main__':
    assert __debug__
    for f in (0,2,6):
        M = make(4,f)
        for j in range(3,9):
            assert signed(M,j)==direct(M,j)
    print('K9, all cycle lengths 3..8 checked against direct permutations')
    for s in (0,1,3,4,9,10):
        holes = [(i,j) for i,j in combinations(range(s),2) if i<8]
        compare(4,2,0,s,holes,8)
    compare(16,0x1e,0x7e,1,[],8)
    compare(16,0x668,0xac8,0,[],8)
    compare(16,0x16,0x3c,2,[(0,1)],8)
    params = (32,0xa141b20a,0x7f2,66)
    holes = list(combinations(range(66),2))[:1088]
    assert compare(*params,holes,8)==[0,0,0,0,0,48799104]
    assert compare(*params,holes[:-1],7)==[0,0,0,0,384]
    # Different degree sequences at fixed L, and a different large q.
    for h in ([(0,1),(1,2),(2,3)],[(0,1),(2,3),(4,5)],[(1,2),(1,3),(1,4)]):
        compare(8,0x4c,0,6,h,8)
    compare(16,0x1e,0x668,4,[(0,2),(0,3)],8)
    print('PASS')
