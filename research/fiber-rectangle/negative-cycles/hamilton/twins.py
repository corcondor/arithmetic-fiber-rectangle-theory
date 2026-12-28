"""Independent parity-rank and local-count checks for fixed minimum degree.

Python 3.10+, standard library. No random samples. A nonzero edge is signed.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, factorial


def matrix(d, miss_a, miss_b):
    """Alternate through all d columns, two fixed endpoints and d-1 rows."""
    paths = list(permutations(range(1,d)))
    used = d*(d+1)-int(miss_a>=0)-int(miss_b>=0)
    count = 0
    pivot = {}
    for cols in permutations(range(d)):
        if cols[0]==miss_a or cols[-1]==miss_b:
            continue
        ab = (1<<cols[0]) | (1<<(d*d+cols[-1]))
        pair = [(1<<a)|(1<<b) for a,b in zip(cols,cols[1:])]
        for P in paths:
            sig = ab
            for row,x in zip(P,pair):
                sig |= x<<(row*d)
            if count==0:
                first = sig
            count += 1
            v = sig ^ first
            while v:
                p = v.bit_length()
                if p not in pivot:
                    pivot[p] = v
                    break
                v ^= pivot[p]
    assert count
    return used-len(pivot), count


def alternating():
    for d in range(3,8):
        counts = Counter()
        paths = 0
        # Omission choices up to column permutations. We retain the multiplicity.
        for a,b,m in [(-1,-1,1),(-1,0,d),(0,-1,d),(0,0,d),(0,1,d*(d-1))]:
            dimension, n = matrix(d,a,b)
            assert dimension == 2*d+2*int(d==3 and a==b==0)
            assert n == factorial(d-1)*(factorial(d)-(int(a>=0)+int(b>=0))*factorial(d-1)
                                        +int(a>=0 and b>=0 and a!=b)*factorial(d-2))
            counts[dimension] += m
            paths += n*m
        assert sum(counts.values()) == (d+1)**2
        print('d',d,'dimensions',sorted(counts.items()),'paths with multiplicity',paths)


def balanced(M,remove):
    # Test after deletion by determining a switching on each component.
    s = {}
    for v in range(len(M)):
        if v!=remove and v not in s:
            s[v] = 1
            stack = [v]
            while stack:
                u = stack.pop()
                for w,sign in enumerate(M[u]):
                    if sign and w!=remove:
                        y = s[u]*sign
                        if w in s and s[w]!=y:
                            return False
                        if w not in s:
                            s[w]=y
                            stack.append(w)
    return True


def marks(M):
    if balanced(M,None) or balanced([[-x for x in row] for row in M],None):
        return "canonical"
    k = sum(balanced(M,v) for v in range(len(M)))
    return "necklace" if k>=2 else "omitted"


def local(d):
    t = d-1
    # A complete high graph minus the variable edges, large enough that
    # deleting a single vertex still leaves a triangle in the fixed part.
    Y = d+4
    N = t+Y
    a,b = t,t+1
    for base in (1,-1):
        C = Counter()
        R = Counter()
        for p,e in product((1,-1),repeat=2):
            for z in (1,0,-1):
                M = [[base*int(i>=a and j>=a and i!=j) for i in range(N)] for j in range(N)]
                M[a][b]=M[b][a]=base*z
                for i in range(t):
                    M[a][i]=M[i][a]=base
                    M[b][i]=M[i][b]=base*p
                    for j in range(i):
                        M[i][j]=M[j][i]=base*e
                C[marks(M),p*e**(t-1)] += 1
        assert sum(C['canonical',s] for s in (1,-1)) == 2
        assert sum(C['necklace',s] for s in (1,-1)) == (4+2*(d==3))*(base==1)
        if d==3:
            assert (C['omitted',1],C['omitted',-1]) == ((3,1) if base==1 else (4,6))
        for values in product((-1,0,1),repeat=comb(d,2)):
            M = [[base*int(i>=a and j>=a and i!=j) for i in range(N)] for j in range(N)]
            for (i,j),v in zip(combinations(range(a,a+d),2),values):
                M[i][j]=M[j][i]=base*v
            for i in range(t):
                for j in range(a,a+d):
                    M[i][j]=M[j][i]=base
            R[marks(M)] += 1
        k = comb(d,2)
        assert R['canonical']==2**k
        assert R['necklace']==k*2**(k-1)*(base==1)
        print('d',d,'template',base,'clique sign relative to template',sorted(C.items()),
              'independent',sorted(R.items()))


def fair_threshold(d):
    # Certified interval for the lower root of p^2 = ((1+p)/2)^(d+2).
    lo,hi = Q(0), Q(2,d)
    test = lambda p: p*p > ((1+p)/2)**(d+2)
    assert not test(lo) and test(hi)
    for _ in range(54):
        x = (lo+hi)/2
        if test(x):
            hi = x
        else:
            lo = x
    unit = 10**9
    i = int(lo*unit)
    assert int(hi*unit)==i
    print('d',d,'threshold floor at 1e-9',i,'ratio at p=1/3',Q(3,2)**d/4)


if __name__=="__main__":
    assert __debug__
    for d in (3,4):
        local(d)
    for d in range(3,9):
        fair_threshold(d)
    alternating()
    print('PASS')
