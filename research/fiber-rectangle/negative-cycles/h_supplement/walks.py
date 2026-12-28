"""Integer certificate for the walk coefficients in the perturbation note."""
from math import comb
from collections import Counter
from itertools import product
def edge(u,v):
    i,j=sorted((u,v));return 1<<(j*(j-1)//2+i)
def cycle(r):
    return sum(edge(i,(i+1)%r) for i in range(r))
def certificate(n,j,F):
    groups=Counter()
    contributions=Counter()
    # Include all j rotations, also when w has a period.
    for w in product(range(n),repeat=j):
        if set(w)!=set(range(n)): continue
        if any(x==y for x,y in zip(w,w[1:]+w[:1])): continue
        f=0
        for x,y in zip(w,w[1:]+w[:1]): f^=edge(x,y)
        if f!=F:continue
        m=tuple(sorted(Counter(w).values(),reverse=True))
        groups[m]+=1
        contributions[m]+=sum((-1)**(t-1)*comb(j-2,t-1) for t in m)
    a=sum(contributions.values())
    assert a%j==0
    print('vertices',n,'length',j,'mask',F,'rooted',sorted(groups.items()),'weight/j',a//j)
    return a//j
if __name__=='__main__':
    assert __debug__
    for j,r,k,c in [(5,3,0,-30),(6,4,0,-120),(7,3,0,126),(7,3,1,-210),(7,3,2,0),(7,5,0,-280)]:
        assert certificate(r+k,j,cycle(r))==c
    assert certificate(5,7,edge(0,1)+sum(edge(i,j) for i in range(2) for j in range(2,5)))==-84
    print('PASS')
