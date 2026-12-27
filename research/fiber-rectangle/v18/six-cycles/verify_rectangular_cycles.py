"""Direct tests for the bipartite Walsh family and the all-positive completion.
Python 3.10 or later, no dependencies. No formulas from other code are imported.
"""
from itertools import combinations, permutations
from collections import Counter
from math import comb

def aff_sum(P):
    z=0
    for x in P: z ^= x
    return z

def planes(q):
    return [P for P in combinations(range(q),4) if not aff_sum(P)]

def evaluate(q,f,P):
    return sum((f>>i)&1 for i in P)%2

def defect(q,f):
    return sum((1+int(0 in P))*evaluate(q,f,P) for P in planes(q))

def cycle_histogram(q,j,bipartite=False):
    """List actual simple cycles, root at minimum vertex, choose one orientation.
    For each cycle, collect its base sign and bit mask for its variable sign.
    Each variable sign is (-1)^f(lambda); bits are in the integer f.
    Vertices 0,...,q-1 are ordinary rows, q is *, q+1,...,2q are columns.
    """
    n=2*q+1
    assert j>=3 and j<=n
    mat=[[None]*n for _ in range(n)]
    for i,k in combinations(range(n),2):
        if i<q and k>q:
            lam=k-q-1
            typ=((i&lam).bit_count()%2,1<<lam)
        elif not bipartite or i==q and k>q:
            typ=(0,0)
        else:
            continue
        mat[i][k]=mat[k][i]=typ
    coeff=Counter()
    total=0
    for V in combinations(range(n),j):
        if bipartite and 2*sum(v<=q for v in V)!=j: continue
        for tail in permutations(V[1:]):
            if tail[0]>tail[-1]:continue
            x=V[0]
            s=mask=0
            for y in tail+(x,):
                if mat[x][y] is None: break
                b,c=mat[x][y]
                mask^=c
                s^=b
                x=y
            else:
                coeff[mask]+=1-2*s
                total+=1
    return (total,coeff)

def negatives(H,f):
    total,coeff=H
    b=total-sum(c*(-1)**((f&a).bit_count()%2) for a,c in coeff.items())
    assert b%2==0
    return b//2

def check5():
    q=4
    bh=[cycle_histogram(q,j,True) for j in [4,6,8]]
    ch=[cycle_histogram(q,j) for j in range(3,10)]
    values=Counter()
    for f in range(1<<q):
        b=tuple(negatives(h,f) for h in bh)
        assert b==(36,104,192)
        values[b]+=1
    print('K(5,4), b4,b6,b8 for all 16 words:',values)
    for f in range(0,1<<q,2):
        c=tuple(negatives(h,f) for h in ch)
        print('K9, f(0)=0, word',format(f,'04b')[::-1],'b3 through b9',c)
    return ch[:4]

def check_completion(q,H):
    base=[negatives(h,0) for h in H]
    changes=Counter()
    for f in range(0,1<<q,2):
        v=[negatives(h,f) for h in H]
        assert v[:3]==base[:3]
        assert base[3]-v[3]==6*q*defect(q,f)
        changes[base[3]-v[3]]+=1
    print('K',2*q+1,'base b3,...,b6',base,'distribution of b6(0)-b6(f)',sorted(changes.items()))
    assert changes[0]==q
    print('all',1<<(q-1),'normalized words PASS')

def check_quad(q):
    # All permutations preserving planes on the labels for small q.
    P=planes(q)
    count=0
    for p in permutations(range(q)):
        if not all(aff_sum(p[i] for i in A)==0 for A in P): continue
        assert all(p[i]^p[j]^p[0]==p[i^j] for i in range(q) for j in range(q))
        count+=1
    expected=q
    for i in range(q.bit_length()-1):expected*=q-2**i
    assert count==expected
    print('q =',q,'plane-preserving permutations:',count)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    check_completion(4,check5())
    check_completion(8,[cycle_histogram(8,j) for j in range(3,7)])
    for n in [4,8]:check_quad(n)
    for m in [2,3,4,5,6]:
        q=1<<m
        print('marked example K(%d,%d)'%(q+1,q+comb(m+2,2)), 'classes',2**(q-m-1))
    print('PASS')
