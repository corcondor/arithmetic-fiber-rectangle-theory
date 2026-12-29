"""Check ten.pdf. Python >= 3.10. No third-party modules or random samples."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from collections import Counter
from math import comb, exp, expm1, log

if not __debug__:
    raise RuntimeError("Enable assertions")

d = F(999, 100)
alpha, beta = F(407, 2000), F(15, 1000)
rho = F(1002, 10000)
MIN_D = d-F(1, 1000)
DEF = F(14, 1000)
SCALE = 10**17

def floorq(x, scale=SCALE):
    return F((x*scale)//1, scale)

def ceilq(x):
    return -floorq(-x)

@lru_cache(maxsize=4096)
def exponential(x):
    # Endpoints are rational. No floating-point approximation enters here.
    assert isinstance(x, F) and 0 <= x <= 16
    term = total = F(1)
    for i in range(1, 93):
        term *= x/i
        total += term
    return floorq(total), ceilq(total+term*x/93/(1-x/94))

def log_series(x):
    assert isinstance(x, F) and 1 <= x <= 2
    v = (x-1)/(x+1)
    v2 = v*v
    term, total = v, F(0)
    for j in range(18):
        total += term/(2*j+1)
        term *= v2
    return floorq(2*total), ceilq(2*(total+term/37/(1-v2)))

LOG2 = log_series(F(2))

@lru_cache(maxsize=4096)
def logs(x):
    assert isinstance(x, F) and x > 0
    k = 0
    while x < 1:
        x *= 2
        k -= 1
    while x > 2:
        x /= 2
        k += 1
    a, b = log_series(x)
    return a+k*LOG2[int(k < 0)], b+k*LOG2[int(k >= 0)]

def L(x):
    return logs(x)[0]

def R(x):
    return logs(x)[1]

def testpoint(x, t, u):
    # Floating arithmetic only chooses a point for the *upper* tangent.
    X, T, U = map(float, (x,t,u))
    lo, hi = 0., 1.
    for _ in range(27):
        r = (lo+hi)/2
        j = X*r
        a = T*U*U
        v = (log((X-j)*(1-2*X-j)/j/(X+j))
             + log(expm1(T*U*X)) - a*j
             - log(-expm1(-a*j)) + (X-j)*a/expm1(a*j))
        if v < 0:
            hi = r
        else:
            lo = r
    return x*F(round(10**7*(lo+hi)/2), 10**7)

def tangent(x, t, u):
    i = testpoint(x,t,u)
    assert 0 < i < x
    s, z = x+i, 1-2*x-i
    a = t*u*u
    ea, eb = exponential(t*u*x)
    fa, fb = exponential(a*i)
    B0, B1 = L(ea-1), R(eb-1)
    C0, C1 = L(1-1/fa), R(1-1/fb)
    entropy = -sum(v*L(v) for v in (i, x-i, s, z))
    V = (entropy+s*B1-t*x*(1-x)+t*((u*u-1)*x*x-u*u*i*i)/2
         +(x-i)*C1+(t-d+MIN_D*R(d/t))/2-(4*x-DEF)*L(u))
    g = (x-i)*z/(i*s)
    low = L(g)+B0-a*i-C1+(x-i)*a/(fb-1)
    high = R(g)+B1-a*i-C0+(x-i)*a/(fa-1)
    assert low <= high
    return V+max(F(0), -i*low, (x-i)*high)

def certificates():
    deficit = (4+3*d+d*d+d**3/6)/exponential(d)[0]
    assert deficit < F(138,10000)
    assert 5/beta+9/(1-3*alpha) < 360
    print("degree deficit per vertex < 0.0138")
    edge = beta
    for a,b,t,u in [(beta, F(1,20), F(103,10), F(14,5)),
                    (F(1,20), F(3,20), F(11), F(1)),
                    (F(3,20), alpha, F(123,10), F(1))]:
        assert a == edge
        edge = b
        # For i in [0,x], exterior entropy is increasing up to s=x+i.
        assert t*u*(1-3*b) > 2
        x = a
        bounds = []
        while True:
            bounds.append(tangent(x,t,u))
            if x == b:
                break
            x = min(x+F(1,500),b)
        mx = max(bounds)
        rest = F(360,8*500**2)
        assert mx < -F(8,10000)
        assert mx+rest < -F(6,10000)
        print("x", a, b, "t", t, "u", u, "nodes", len(bounds),
              "upper millionths", -int((-mx*10**6)//1))
    assert edge == alpha
    assert alpha*(1-beta)/2 > rho > 1/d
    assert 2*beta < alpha
    # X counts independent new closing edges. c/(c-d) <= 1000.
    assert (1-1/exponential(F(16))[0])*rho-1/d-F(16*1000,10**9) > F(8,10**5)
    print("sprinkling margin per (c-d)n > 0.00008")

def endpoints(P,adj):
    todo = [P]
    seen = {P}
    T = 0
    while todo:
        Q = todo.pop()
        T |= 1<<Q[-1]
        for k,v in enumerate(Q[:-2]):
            if adj[v]>>Q[-1]&1:
                R = Q[:k+1]+Q[:k:-1]
                if R not in seen:
                    seen.add(R)
                    todo.append(R)
    return T

def sets(n):
    return list(combinations(range(n),2))

def graph(n,edges):
    a = [0]*n
    for u,v in edges:
        a[u] |= 1<<v
        a[v] |= 1<<u
    return a

def rotation(n):
    red = [(v,(v+1)%n) for v in range(n)]
    cy = graph(n,red)
    extra = [(i,j) for i,j in sets(n) if not cy[i]>>j&1]
    checked = 0
    for mask in range(1<<len(extra)):
        a = graph(n,red+[e for j,e in enumerate(extra) if mask>>j&1])
        reachable = {0}
        # Any union of any of the 2n cuts and directions is tested.
        for direction in (-1,1):
            for start in range(n):
                P = tuple((start+i*direction)%n for i in range(n))
                T = endpoints(P,a)
                reachable |= {U|T for U in reachable}
        for U in sorted(reachable-{0}):
            B = I = N = 0
            for v in range(n):
                if U>>v&1:
                    B |= cy[v]
                    N |= a[v]
                    if not U&cy[v]:
                        I |= 1<<v
            assert not (N & ~U & ~B)
            assert all(not (I&a[v]) for v in range(n) if I>>v&1)
            assert (N&~U).bit_count() <= U.bit_count()+I.bit_count()
            checked += 1
    print("n",n,"chord sets",1<<len(extra),"distinct nonempty unions per graph, total",checked)

def exact(n):
    # Count by the two elementary observables before and after factoring
    # the generating polynomial. I, U fixed by label symmetry.
    edges = sets(n)
    tests = 0
    for k in range(1,n+1):
        U = (1<<k)-1
        table = Counter()
        for mask in range(1<<len(edges)):
            a = graph(n,[e for j,e in enumerate(edges) if mask>>j&1])
            out = sum(bool(a[v]&U) for v in range(k,n))
            vol = sum(a[v].bit_count() for v in range(k))
            for j in range(1,k+1):
                I = (1<<j)-1
                if any(a[v]&I for v in range(j)):
                    continue
                if any(not (a[v]&I) for v in range(j,k)):
                    continue
                table[j,out,vol,mask.bit_count()] += 1
        for p,u in [(F(1,5),F(14,5)), (F(1,2),F(1)), (F(4,5),F(5,3))]:
            Z = Counter()
            for (j,out,vol,m),num in table.items():
                Z[j,out] += num*p**m*(1-p)**(len(edges)-m)*u**vol
            for j in range(1,k+1):
                C = (1-p)**k
                T = (1-p+p*u)**k-C
                B = 1-p+p*u*u
                D = (1-p)**comb(j,2)*B**comb(k-j,2)*(B**j-(1-p)**j)**(k-j)
                for out in range(n-k+1):
                    val = D*comb(n-k,out)*T**out*C**(n-k-out)
                    assert Z[j,out]==val
                    tests+=1
    print("n",n,"weighted identities",tests)

if __name__ == '__main__':
    certificates()
    for order in range(3,6):
        exact(order)
    for order in range(3,7):
        rotation(order)
