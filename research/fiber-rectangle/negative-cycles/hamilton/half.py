"""Degree weights and endpoint expansion for c >= 17/2.
Python 3.10+, standard library only. Put nine.py and ten.py alongside.
Floating point is used to propose a tangent or a bracket, never to accept it.
"""
from fractions import Fraction as F
from itertools import combinations
from math import factorial, comb
from functools import lru_cache
from ten import exponential, L, R
from nine import poisson_maximum, point, tail

if not __debug__:
    raise RuntimeError("Run without -O")

D = F("8.499")
A, B, CUT = F(".12"), F(".008"), F(".056")

# x range, mesh, t, u, v, k, q, b, eta, w (use w=0 to omit exterior penalty)
ROWS = [
    (".004", ".018", ".001", "8.71", "3.5", "8", 2, ".09", B, 1, "0"),
    (".018", ".056", ".002", "8.85", "2.5", "5", 3, ".08", B, 1, "0"),
    (".056", ".056", ".001", "8.93", "1.95", "2.94", 4, ".072", 0, 0, "8.67"),
    (".056", ".094", ".002", "9.16", "1.6", "2.6", 4, ".086", 0, 1, "8.66"),
    (".094", ".12", ".002", "9.39", "1.39", "1.75", 5, ".07", 0, 1, "8.67"),
]


@lru_cache(None)
def outside(t, lo, v, k, w):
    """Upper bound on the added term per vertex of Z."""
    if w == 0:
        return F(0)
    el, eh = exponential(w)
    def q(j):
        short = sum((1-v**(a-j))*w**a/factorial(a) for a in range(j))
        return 1-short/el, 1-short/eh
    ll, lh = q(k)
    ul, uh = q(k-1)
    assert 0 < ll <= lh < ul <= uh < 1
    sl, sh = ul/lh-1, uh/ll-1
    assert 0 < sl <= sh < F(".1")
    bound = R(lh)-w*sl+t*(1-lo)*(exponential(2*sh)[1]-1)/2
    assert bound < 0
    return bound


def tangent(x,t,u,v,k,q,b,eta,cap,pen):
    # i log K + z pen = i (log K - pen) + (1 - 2x + b) pen.
    i = point(x,t,u,q,b,eta,L(cap)-pen)
    assert 0 < i < x
    j = x-i
    y = x+i-b
    z = 1-x-y
    m = t*(x+(u-1)*i)
    w = t*u*i
    gm, gM = exponential(m)
    gw, gW = exponential(w)
    al, ah = gw-1-w/2, gW-1-w/2
    assert 0 < al <= ah
    deficit = sum((k-a)*D**a/factorial(a) for a in range(k))/exponential(D)[0]
    h = -sum(p*L(p) for p in (i,j,z))
    # The smooth extension can have y < 0. Take the log bound with its sign.
    val = (h-t*x*(1-x)-t*i*i/2-t*i*j
           +(t-D+D*R(D/t))/2+deficit*R(v)
           -y*(1+(L(q) if y >= 0 else R(q)))+q*(gM-1-eta*m)
           +j*R(1+t*q*eta)+i*R(cap)+j*R(ah)+z*pen)
    k0 = q*t*(u-1)
    low = (L(j*z/(i*q))+t*(i-x)+k0*(gm-eta)
           -R(1+t*q*eta)+L(cap)-R(ah)+j*t*u*(gw-F(1,2))/ah-pen)
    high = (R(j*z/(i*q))+t*(i-x)+k0*(gM-eta)
            -L(1+t*q*eta)+R(cap)-L(al)+j*t*u*(gW-F(1,2))/al-pen)
    assert low <= high
    return val+max(F(0), -i*low, j*high)


def ceil6(x):
    return -int((-x*10**6)//1)


def expansion():
    assert 2*CUT < A
    next_small, next_large = B/2, CUT
    special = 0
    total = 0
    for index,row in enumerate(ROWS,1):
        lo,hi,step,t,u,v,k,q,b,eta,w = map(F,row)
        assert k.denominator == 1 and k >= 2
        k = int(k)
        assert D <= t and u > 1 and v > 1 and 0 < q < 1-3*hi
        assert step > 0 and 0 < lo <= hi
        if b:
            assert eta == 1 and b == B and lo == next_small
            next_small = hi
        elif not eta:
            assert lo == hi == CUT
            special += 1
        else:
            assert eta == 1 and lo == next_large
            next_large = hi
        assert q*(t*(u-1))**2*exponential(t*u*hi)[1] < 4/hi+t
        cap = poisson_maximum(k,u,v,t*u*q*eta)
        pen = outside(t,lo,v,k,w)
        nodes = []
        x = lo
        while True:
            nodes.append(tangent(x,t,u,v,k,q,b,eta,cap,pen))
            if x == hi:
                break
            x = min(hi,x+step)
        total += len(nodes)
        error = (1/lo+9/(1-3*hi))*step**2/8 if hi > lo else F(0)
        print("row",index,"nodes",len(nodes),"upper millionths",
              *map(ceil6,(cap,pen,max(nodes),error)))
        assert max(nodes)+error < -F(1,2000)
    assert (next_small, special, next_large) == (CUT,1,A)
    print("expansion nodes",total)


def margins():
    delta = F("1e-10")
    eps = F("1e-8")
    lowers = []
    for i in range(85,90):
        c = F(i,10)
        stop = c+F(1,10)
        bottom = c-F('.0009') if i == 85 else c
        z = A*bottom/2
        h = (1-z)*z**11/(1-z**11)
        f = [F(0)]*16
        for k in range(16,27):
            f.append((h+f[-1])/z)
        assert f[26] == 1 and all(x <= y for x,y in zip(f,f[1:]))
        assert all(z*f[k]-f[k-1] == h for k in range(16,27))
        assert (1-2*delta)*bottom > c-F(".001") >= D
        mu = sum((f[k]-f[k-1])*tail(stop,k-2)[1] for k in range(16,27))
        before = (h*tail(c-F(".001"),16)[0]
                  -(h+1-z)*tail(stop,25)[1]-z*B*mu)
        print("degree interval",i,"mu upper billionths",
              -int((-mu*10**9)//1),"gain lower billionths",int(before*10**9//1))
        assert before > F("1e-6") and 2*h+1 < 2
        gain = before-(h+h+1-z+z)*eps
        assert gain > F("9e-7")
        lowers.append(gain)
    # The slack at the left endpoint allows a short deletion flow.
    assert F("8.5")*(1-F(".0001")) > F("8.4991")
    # Divide final exponents by 2 delta n. Allow 1e-8 for present incidences.
    assert 1/exponential(F(12))[0]**2 < F("1e-10")
    kappa = F("1e-18")
    allowance = (1+3*delta)*(1+40*delta)+24*kappa/(2*delta)
    return_rate = (1-2*delta)**52*(1-F("1e-10"))*(1+F("9e-7")-eps)
    assert return_rate-allowance > F("5e-7")
    print("final exponent margin after scaling by 2 delta",
          int((return_rate-allowance)*10**9//1),"billionths")


def survey(n):
    """A fixed planted tour, then the inverse-count tilt.
    Every chord has probabilities (4,1,1)/6 for absent, removed, retained.
    Compare joint bad-vertex events to the independent marked law.
    """
    from itertools import permutations
    from math import lcm
    vertices = tuple(range(n))
    cy = {tuple(sorted((v,(v+1)%n))) for v in vertices}
    chords = [e for e in combinations(vertices,2) if e not in cy]
    r = len(chords)
    q = 1 << r
    def edge(x,y):
        e = tuple(sorted((x,y)))
        return 0 if e in cy else 1 << chords.index(e)
    H = [0]*q
    adj = [[0]*n for _ in range(q)]
    for pi in permutations(vertices):
        used = 0
        for x,y in zip(pi,pi[1:]):
            used |= edge(x,y)
        x,y = pi[0],pi[-1]
        adj[used][x] |= 1 << y
        if x == 0 and pi[1] < y:
            H[used | edge(x,y)] += 1
    for i in range(r):
        bit = 1 << i
        for state in range(q):
            if state & bit:
                H[state] += H[state^bit]
                for v in vertices:
                    adj[state][v] |= adj[state^bit][v]
    assert H[0] == 1 and H[-1] == factorial(n-1)//2
    den = lcm(*H)
    thresholds = range(2,n-1)
    u = 1 << n
    index = [[sum(1<<v for v in vertices if a[v].bit_count() <= t)
              for a in adj] for t in thresholds]
    base = [0]*u
    total = [[0]*u for _ in thresholds]
    num = [[0]*u for _ in thresholds]
    normal = 0
    pairs = 0
    for state in range(q):
        chosen = state.bit_count()
        w0 = 4**(r-chosen)
        w = w0*(den//H[state])
        degree = [sum(1 for i,e in enumerate(chords) if state & (1<<i) and v in e)
                  for v in vertices]
        # f(deg(v)) = (deg(v)-2)/(n-3). Omit the common denominator.
        product = [1]*u
        for m in range(1,u):
            bit = m & -m
            product[m] = degree[bit.bit_length()-1]*product[m^bit]
            base[m] += w0*2**chosen*product[m]
        sub = state
        while True:
            pairs += 1
            normal += w
            for j,by_graph in enumerate(index):
                who = by_graph[sub]
                m = who
                while m:
                    total[j][m] += w
                    num[j][m] += w*product[m]
                    m = (m-1)&who
            if not sub:
                break
            sub = (sub-1)&state
    assert pairs == 3**r
    mu = F(1,3)
    strict = 0
    for m in range(1,u):
        k = m.bit_count()
        assert 0 < base[m] <= (6**r*(n-3)**k*mu**k
                                *(1+F(1,3)*(mu**-2-1))**comb(k,2))
        for j in range(len(index)):
            left = num[j][m]*6**r
            right = total[j][m]*base[m]
            assert 0 <= left <= right
            strict += int(left < right)
    for j in range(len(index)):
        for k in range(1,n+1):
            lhs = sum(total[j][m] for m in range(1,u) if m.bit_count() == k)
            rhs = 0
            for state in range(q):
                w = 4**(r-state.bit_count())*(den//H[state])
                sub = state
                while True:
                    rhs += w*comb(index[j][sub].bit_count(),k)
                    if not sub:
                        break
                    sub = (sub-1)&state
            assert lhs == rhs and lhs <= normal*comb(n,k)
    print("marked",n,"states",pairs,"tests",len(index)*(u-1),"strict",strict)


def boxes():
    """Endpoint allocation, allowing loops in the auxiliary Poisson graph."""
    from itertools import product
    checked = 0
    for n in range(2,6):
        for slots in (0,2,4,6):
            for z in range(1,n+1):
                # k=3 and v=2. Common factor 2**(-3*z) is omitted.
                def g(j):
                    return 2**min(j,3)
                tot = 0
                for seq in product(range(n),repeat=slots):
                    a = 1
                    for i in range(z):
                        a *= g(seq.count(i))
                    tot += a
                p = [F(1)]
                for i in range(n):
                    c = [F(g(j) if i < z else 1,factorial(j)) for j in range(slots+1)]
                    p = [sum(p[j]*c[l-j] for j in range(min(l+1,len(p)))) for l in range(slots+1)]
                assert tot == factorial(slots)*p[slots]
                checked += 1
    print("exterior occupancy identities",checked)


def flow(n):
    """Compare the tour reliability derivative to the pivotal count.
    Work for every host, and with every subgraph size at once.
    """
    from itertools import permutations
    edges = list(combinations(range(n),2))
    m = len(edges)
    q = 1 << m
    full = q-1
    def edge(x,y):
        return 1 << edges.index(tuple(sorted((x,y))))
    h = [0]*q
    fixed = [full]*q
    for pi in permutations(range(1,n)):
        if pi[0] < pi[-1]:
            tour = (0,)+pi+(0,)
            mask = sum(edge(x,y) for x,y in zip(tour,tour[1:]))
            h[mask] += 1
            fixed[mask] = mask
    def zeta(table, intersection=False):
        for i in range(m):
            bit = 1 << i
            for a in range(q):
                if a & bit:
                    if intersection:
                        table[a] &= table[a^bit]
                    else:
                        table[a] += table[a^bit]
    zeta(h)
    zeta(fixed,True)
    assert h[full] == factorial(n-1)//2
    hosts = sum(x>0 for x in h)
    tests = 0
    previous = [0]*q
    for j in range(n,m+1):
        count = [int(h[a]>0 and a.bit_count() == j) for a in range(q)]
        pivots = [fixed[a].bit_count()*count[a] for a in range(q)]
        zeta(count)
        zeta(pivots)
        for a in range(q):
            size = a.bit_count()
            if size >= j and h[a]:
                # Bernstein coefficients in r^j(1-r)^(size-j).
                assert j*count[a]-(size-j+1)*previous[a] == pivots[a]
                assert count[a] <= h[a]*comb(size-n,j-n)
                assert 0 <= pivots[a] <= n*count[a]
                tests += 1
        previous = count
    print("deletion flow",n,"hosts",hosts,"coefficients",tests)


if __name__=="__main__":
    expansion()
    margins()
    boxes()
    for n in range(4,7):
        survey(n)
    for n in range(3,7):
        flow(n)
