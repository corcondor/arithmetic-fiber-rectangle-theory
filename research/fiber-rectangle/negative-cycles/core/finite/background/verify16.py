"""Exact interval postprocessing for h=16, N=32768 or 32769. Python 3.10+."""
from fractions import Fraction as Q
from itertools import accumulate
from math import comb, factorial, prod
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")
h, N, K, bits = 16, int(sys.argv[1]) if len(sys.argv)>1 else 32769, 18, 416
assert N in (32768,32769)
multiplier=1 if N%2 else 2
rho = Q(1, 25)
db = 2**15 * factorial(15) * factorial(7)
print("h, N, spins, Delta b_24", h, N, h+N, db)
print("Taylor degree, fractional bits, tail ratio", 2*K, bits, rho)

def show(name, lo, hi, places, exponent=0):
    # The endpoints must round to the same displayed value.
    L = 10**places
    i = round(lo * L * 10**(-exponent))
    assert lo <= hi and i == round(hi * L * 10**(-exponent)), name
    suffix = f"e{exponent}" if exponent else ""
    print(name, f"{i//L}.{i%L:0{places}}{suffix}")

# Sorted partial sums bound both signs for centrally symmetric lists.
for parity in [0, 1]:
    q = [0] * (N-2**15)
    for j in range(parity, h+1, 2):
        q += [h-2*j] * comb(h, j)
    q.sort()
    assert len(q) == N and q == [-v for v in reversed(q)]
    assert sum(v*v for v in q) == h*2**15
    L = 10**12
    b = [-((s*L)//(t*(N-t))) for t,s in enumerate(accumulate(q),1) if t<N]
    M1, M2, U = Q(sum(b),L), Q(sum(x*x for x in b),L*L), Q(max(b),L)
    assert min(b) >= 0 and U < 1
    assert M1/(5*(2*K+1)) + 2*M2/(2*K+1) + 2*U**2 < rho
    print("+-"[parity], "M1 M2 U", M1, M2, U)

head, *rows = Path(__file__).with_name("coefficients.txt" if N%2 else "coefficients_even.txt").read_text().splitlines()
assert head == f"input {h} {N} {K} {bits}" and len(rows) == K
lo, hi = [Q(1),Q(1)], [Q(1),Q(1)]
for k,row in enumerate(rows,1):
    j, d, x, e, y, f = map(int,row.split())
    assert j == 2*k and d == 2**(2*bits) * prod(range(N-j+1,N+1))
    assert x >= e >= 0 and y >= f >= 0
    if j < h:
        assert x == y
    if j == h:
        show("Delta c16", Q(x-y-e-f,d), Q(x-y+e+f,d), 16, -56)
    for a,(v,w) in enumerate(((x,e),(y,f))):
        low, high = Q(v-w,d), Q(v+w,d)
        if k == 1:
            # Rank generating function gives c2 independently.
            G = 10**140
            r = sum(G//(t*t) for t in range(1,N))
            unit = Q(h*2**15, N*(N-1)*G)
            assert low <= r*unit <= (r+N-1)*unit <= high
        lo[a] += low
        hi[a] += high
        if k == K:
            tail = high*rho/(1-rho)
            assert tail < Q(14,10**74)
            hi[a] += tail
print("absolute tail < 1.4e-73 per table")
for a in [0,1]:
    show("F"+"+-"[a], lo[a], hi[a], 70)
d0, d1 = lo[0]-hi[1], hi[0]-lo[1]
assert 0 < d0 < d1 and d1-d0 < Q(28,10**74)
show("Delta gamma / A_N", multiplier*d0, multiplier*d1, 16, -56 if N%2 else -55)
p0, p1 = d0/hi[1], d1/lo[1]
show("percent", 100*p0, 100*p1, 16, -54)
r0 = 2*N**h*d0/(db*(lo[0]+hi[1]))
r1 = 2*N**h*d1/(db*(hi[0]+lo[1]))
show("Rhat", r0, r1, 18)
factor = Q(factorial(7),h)*prod(Q(N+2*j-h-1,N) for j in range(h+1))
if N%2: show("X", factor*r0, factor*r1, 16)
scale = Q(N**h,2**17*factorial(15))
Y0, Y1 = scale*p0/(1+p0), scale*p1
show("Y", Y0, Y1, 16)

# Euler transform for Dirichlet eta. Each forward difference is in [0,1].
def zeta(s, steps=112):
    a = [Q(1, j**s) for j in range(1,steps+1)]
    u = Q(0)
    for i in range(steps):
        assert 0 <= a[0] <= 1
        u += a[0]/2**(i+1)
        a = [x-y for x,y in zip(a, a[1:])]
    w = 1-Q(1,2**(s-1))
    return u/w, (u+Q(1,2**steps))/w

# B = tan(pi*z)/(pi*z); (zB)' = 1 + pi^2*z^2*B^2.
def tangent(pi2):
    b = [Q(1)]
    for i in range(1,9):
        b.append(pi2*sum(b[j]*b[i-1-j] for j in range(i))/(2*i+1))
    return b

b0, b1 = map(tangent, (6*x for x in zeta(2)))
odds = {r:zeta(2*r+1) for r in range(1,8)}
def negative_part(b,i):
    return b[7]+sum(2*r*odds[r][i]*b[7-r] for r in range(1,8))
beta0, beta1 = b0[8]/2-negative_part(b1,1), b1[8]/2-negative_part(b0,0)
z0,z1 = zeta(16)
show("zeta(16)", z0, z1, 20)
show("beta8", beta0, beta1, 20)
show("8*beta8/N", 8*beta0/N, 8*beta1/N, 20)
a0, a1 = Y0-z1, Y1-z0
e0, e1 = a0-8*beta1/N, a1-8*beta0/N
assert 0 < e0 < e1 < a0 < a1
show("Y - zeta(16)", a0, a1, 12, -4)
show("Y - zeta(16) - 8*beta8/N", e0, e1, 10, -7)
show("error reduction factor", a0/e1, a1/e0, 7)
print("Exact rational lower and upper endpoints for Delta gamma / A_N")
print(multiplier*d0)
print(multiplier*d1)

# Direct subset recurrence as an independent test of both folds.
if len(sys.argv)>2:
    n=9 if N%2 else 10
    file=Path(sys.argv[2])
    hdr,*test=file.read_text().splitlines()
    assert hdr==f"input 4 {n} 4 416" and len(test)==4
    for parity in [0,1]:
        q=[0]*(n-8)
        for j in range(parity,5,2):
            q += [4-2*j]*comb(4,j)
        dp=[[Q(1)]+[Q(0)]*8]
        for m in range(1,1<<n):
            ix=[i for i in range(n) if (m>>i)&1]
            t=len(ix)
            row=[sum(dp[m^(1<<i)][j] for i in ix)/t for j in range(9)]
            if t<n:
                u=Q(sum(q[i] for i in ix),t*(n-t))
                for j in range(1,9):row[j]+=row[j-1]*u
            dp.append(row)
        for row in test:
            j,d,x,e,y,f=map(int,row.split())
            v,w=[(x,e),(y,f)][parity]
            assert abs(dp[-1][j]*d-v)<=w
