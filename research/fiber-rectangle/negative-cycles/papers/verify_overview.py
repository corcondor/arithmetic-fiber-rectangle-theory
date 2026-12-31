"""Independent checks of the numerical examples. Python >=3.10, standard library.
These are finite checks. They do not establish the general theorems or conjecture.
"""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import prod, factorial, perm
from functools import cache

# All simple cycles, one orientation and one starting point. Missing edges are 0.
def negative(g, k):
    n = len(g)
    for s in range(n):
        for rest in permutations(range(s+1, n), k-1):
            if rest[0] > rest[-1]:
                continue
            c = (s,) + rest
            if prod(g[c[i-1]][c[i]] for i in range(k)) < 0:
                yield frozenset(c)

def bipartite(S):
    # A column permutation followed by an ordered row tuple gives an oriented
    # alternating tour. Fix the least row as start and compare its neighbours.
    counts = []
    rectangles = []
    for k in (2, 3, 4):
        b = 0
        for r in permutations(range(4), k):
            if r[0] != min(r):
                continue
            for c in permutations(range(8), k):
                if c[0] > c[-1]:
                    continue
                if prod(S[r[i]][c[i]]*S[r[i]][c[i-1]] for i in range(k)) < 0:
                    b += 1
                    if k == 2:
                        rectangles.append(set(r) | {4+j for j in c})
        counts.append(b)
    D = sum(x.isdisjoint(y) for x,y in combinations(rectangles,2))
    assert counts == [88,672,2512]
    # Independently apply Q to the unnormalised sign wavefunction.
    psi = {J:prod(S[i][c] for i,c in enumerate(J)) for J in permutations(range(8),4)}
    a = b = 0
    for J, val in psi.items():
        y = 0
        for i,j in combinations(range(4),2):
            K = list(J)
            K[i],K[j] = K[j],K[i]
            y += (val-psi[tuple(K)])//2
        a += val*y
        b += y*y
    L = F(a,len(psi))
    T = L**2-F(b,len(psi))
    assert L == F(22,7)
    assert T == L**2-5*L+F(3*counts[1],perm(8,3))-F(8*D,perm(8,4))
    G = [[sum(x*y for x,y in zip(row,col)) for col in S] for row in S]
    det = sum((-1)**sum(p[i]>p[j] for i,j in combinations(range(4),2))
              * prod(G[i][p[i]] for i in range(4)) for p in permutations(range(4)))
    assert det == 4*counts[2] + 16*D - 20*counts[1]
    return counts, D, det, L, T

def read(words):
    return [[1 if x=="+" else -1 for x in row] for row in words.split()]

S0 = read("++++++++ +++----+ ++-+--+- ++----++")
S1 = read("++++++++ ++++--++ ++---+-+ ++---++-")
s = [bipartite(S) for S in (S0,S1)]
assert [a[1] for a in s] == [340,356] and s[0][-1]-s[1][-1] == F(8,105)
assert [a[2] for a in s] == [2048,2304]
for i,(b,D,det,L,T) in enumerate(s):
    print(f"S{i}: b={b}, D={D}, det={det}, L={L}, T={T}")
print("T0 - T1 =", s[0][-1]-s[1][-1])

def spin(parity):
    h, N = 4, 9
    cols = [w for w in product((-1,1),repeat=h) if prod(w)==parity] + [(-1,)*h]
    def entry(i,j):
        if i==j:
            return 0
        if i>j:
            return entry(j,i)
        return 1 if i>=h else -1 if j<h else cols[j-h][i]
    g = [[entry(i,j) for i in range(h+N)] for j in range(h+N)]
    counts = [sum(1 for _ in negative(g,k)) for k in range(3,7)]
    q = [u+v-w-z for u,v,w,z in cols]
    assert sum(q)==0
    # Average over the last label in each prefix set.
    @cache
    def path(mask):
        if not mask:
            return F(1)
        t = mask.bit_count()
        a = t*(N-t)
        labels = [i for i in range(N) if (mask>>i)&1]
        factor = F(a,a+sum(q[i] for i in labels)) if t<N else F(1)
        return factor*sum(path(mask^(1<<i)) for i in labels)/t
    return counts, F(N,2**(N-1)*factorial(N-1))*path((1<<N)-1), sum(x**h for x in q)

p,m = spin(1),spin(-1)
assert p[0]==[114,944,7260,50320] and m[0]==[114,944,7260,50272]
assert p[2]-m[2]==384 and p[1]/m[1]==F(48547267998125,46324644585351)
print(f"13 spins: b+={p[0]}, b-={m[0]}, delta P4={p[2]-m[2]}")
print(f"gamma+={p[1]}, gamma-={m[1]}, ratio={p[1]/m[1]}")

# Formal power series calculation using a truncated coefficient ring.
def evaluation(r, q=2):
    def sub(a,b):
        return tuple(x-y for x,y in zip(a,b))
    def mul(a,b):
        return tuple(sum(a[i]*b[n-i] for i in range(n+1)) for n in range(r))
    def gap(i,j):
        d=sub(points[i],points[j])
        return mul(d,d)
    def grid(i):
        a=[i]
        for n in range(1,r):
            a.append(sum(a[j]*a[n-1-j] for j in range(n))-(r+1)*a[n-1])
        return tuple(a)
    points = [grid(i) for i in range(r+1)]
    @cache
    def phi(I):
        if len(I)==2:
            a=gap(*I)
            b=a
            for _ in range(q-1):
                b=mul(b,a)
            return b
        parts=[]
        for j,i in enumerate(I):
            d=sub(gap(I[j-1],i),gap(i,I[(j+1)%len(I)]))
            parts.append(mul(d,phi(I[:j]+I[j+1:])))
        return tuple(map(sum,zip(*parts)))
    return phi(tuple(range(r+1)))[-1]

values = [evaluation(r) for r in range(1,6)]
assert values == [1,-36,1728,144000,35500032]
print("L1 through L5:",values)
assert -F(10*8*2,3)*values[1] == 1920
assert -F(14*12*6,4)*values[2] == -435456
assert F(256*3**3,2**2)==1728
# Product (1-t)^2 (1-4t) gives a scalar recurrence after taking the linear term.
a = [evaluation(2,q) for q in range(2,11)]
assert a[:3]==[-36,-216,-972]
assert all(a[i]==6*a[i-1]-9*a[i-2]+4*a[i-3] for i in range(3,len(a)))
print("Depth-two coefficients:",a)
print("All checks passed.")

