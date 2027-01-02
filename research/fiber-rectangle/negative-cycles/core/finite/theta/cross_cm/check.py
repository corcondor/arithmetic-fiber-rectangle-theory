"""Exact verification for negative-triangle CM and signed 6-cycle identities.
Python >= 3.10. No external dependencies. Keep assertions enabled.
"""
from itertools import combinations, permutations,product
from math import prod,isqrt,comb
from random import Random
from collections import Counter
from fractions import Fraction as F
if not __debug__:raise ValueError('Keep assertions enabled')
def make(s):
    T=[u for u in product([-1,1],repeat=4) if prod(u)==s]+[(-1,)*4]
    def e(i,j):
        if i>j:i,j=j,i
        if i==j:return 0
        if j<4:return -1
        if i>=4:return 1
        return T[j-4][i]
    return [[e(i,j) for i in range(13)] for j in range(13)]
def matprod(X,Y):
    yt=list(zip(*Y))
    return [[sum(u*v for u,v in zip(x,y)) for y in yt] for x in X]
def cycles(G,m):
    count=0
    for v in combinations(range(len(G)),m):
        for tail in permutations(v[1:]):
            if tail[0]>tail[-1]:continue
            z=v[:1]+tail
            if prod(G[i][j] for i,j in zip(z,z[1:]+z[:1]))<0:
                count+=1
    return count
def calc(G):
    n=len(G)
    B=[set(t) for t in combinations(range(n),3) if prod(G[i][j] for i,j in combinations(t,2))<0]
    pairs=Counter(len(C&D) for C,D in combinations(B,2))
    cube=matprod(G,matprod(G,G))
    tr6=sum(t*t for row in cube for t in row)
    b3=len(B)
    b4=cycles(G,4)
    b6=cycles(G,6)
    assert tr6%24 == ((n-1)**6+n-1)%24
    assert b6==4*pairs[1]+((n-1)**6+n-1-tr6)//24-(4*n-6)*b4-6*comb(n-3,2)*b3
    return (b3,b4,b6,tr6,pairs[0],pairs[1],pairs[2])
def family():
    p=calc(make(1))
    m=calc(make(-1))
    print('b3,b4,b6,tr6,n0,n1,n2')
    print('plus',p)
    print('minus',m)
    print('delta',tuple(a-b for a,b in zip(p,m)))
    assert p[2]==50320 and m[2]==50272
    assert (p[4]-m[4],p[5]-m[5],p[6]-m[6])==(-12,12,0)
    return p,m
def other_graphs():
    # All K6 up to vertex switching. Normalize edges at 0 to +1.
    for signs in product([-1,1],repeat=10):
        G=[[int(i!=j) for j in range(6)] for i in range(6)]
        for e,(i,j) in zip(signs,combinations(range(1,6),2)):
            G[i][j]=G[j][i]=e
        calc(G)
    rng=Random(20261231)
    for n in (7,8,9):
        for _ in range(20):
            G=[[0]*n for _ in range(n)]
            for i,j in combinations(range(n),2):G[i][j]=G[j][i]=rng.choice([-1,1])
            calc(G)
    print('K6: 1024 rooted switching representatives. K7-K9: 60 additional examples. PASS')
def theta(B=10000):
    T=[Counter() for k in range(3)]
    h=isqrt(B)
    for x in range(-h,h+1):
        for y in range(-h,h+1):
            for k in range(3):
                d=3*(x*x+y*y)+2*k*x*y
                if d<=B:T[k][d]+=1
    # Independent parity representation as u^2+2v^2
    R=Counter(u*u+2*v*v for u in range(-h,h+1) for v in range(-h,h+1) if (u-v)%2==0 and u*u+2*v*v<=B)
    assert R==T[1]
    primes=[p for p in range(5,B+1) if all(p%k for k in range(2,isqrt(p)+1))]
    for p in primes:
        assert T[0][p]==0
        assert T[1][p]==4*int(p%8==3)
        if p%40 in (11,19):assert T[2][p]==0
    print('primes 5..%d:'%B,len(primes),'in 11,19 mod40:',sum(p%40 in (11,19) for p in primes))
    return T
def exact_j():
    # Positive sqrt(2), sqrt(5). Entries rational + quadratic*sqrt(d).
    for d,a,b,A,B in [(2,26125000,-18473000,52250000,12167000000),
                         (5,632000,-282880,1264000,-681472000)]:
        assert a*a+d*b*b-A*a+B==2*a*b-A*b==0
    assert F(2*18473000,9236500)==4
    print('two class polynomials: exact substitutions PASS')
def tunnel(G):
    # For each balanced state of the four row spins, sum monotone paths
    # from all plus to all minus in the 9-spin block.
    m=9
    total=[]
    for row in product([-1,1],repeat=4):
        if sum(row):continue
        q=[sum(G[i][4+j]*row[i] for i in range(4)) for j in range(m)]
        assert sum(q)==0
        states=[F(1)]
        for mask in range(1,1<<m):
            I=[j for j in range(m) if mask>>j&1]
            r=len(I)
            gap=2*(r*(m-r)+sum(q[j] for j in I))
            assert (r==m and gap==0) or gap>0
            states.append(sum(states[mask^(1<<j)] for j in I)/(gap or 1))
        # Factor 2 for gap cancels the shared-layer weight 1/2 in part III, sec. 9.
        total.append(states[-1])
    assert len(set(total))==1
    return total[0]
if __name__=='__main__':
    p,m=family()
    other_graphs()
    T=theta()
    sums=lambda e,i:sum(e[k+4]*T[k][i] for k in range(3))
    print('theta[11], plus,minus,delta:',sums(p,11),sums(m,11),sums(p,11)-sums(m,11))
    assert sums(p,11)-sums(m,11)==p[2]-m[2]
    print('delta theta, up to q^40:',[(i,sums(p,i)-sums(m,i)) for i in range(41) if sums(p,i)!=sums(m,i)])
    exact_j()
    gp=tunnel(make(1))
    gm=tunnel(make(-1))
    print('gamma+, gamma-, delta, delta/theta[11] (gap convention)')
    print(gp,gm,gp-gm,(gp-gm)/48)
    A9=F(9,256*40320)
    assert gp/A9==F(5975048369,2766234240) and gm/A9==F(1403777108647,681080400000)
    assert (gp-gm)/48/A9*9**4==F(3333935119161,246646400000)
    print('ALL PASS')

