"""Independent checks for the conditioned Hamiltonian model. No packages.

Run python -B conditioned.py in this directory. Natural logarithm and exponential
bounds in this file use rational arithmetic. The rotations below operate on
actual ordered spanning paths, not on degree counts or on walks.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations
from math import comb, factorial
from collections import Counter, deque

d = F(119, 10)
alpha, beta, rho = F(17,100), F(7,1000), F(843,10000)


def atanh_bound(u):
    """Bounds for log((1+u)/(1-u)) at 0 <= u <= 1/3."""
    assert 0 <= u <= F(1, 3)
    lo = sum(2*u**(2*j+1)/(2*j+1) for j in range(14))
    return lo, lo+2*u**29/(29*(1-u*u))


L2 = atanh_bound(F(1,3))


@lru_cache(None)
def log_bounds(x):
    assert 0 < x <= 1
    k = 0
    while x < 1:
        x *= 2
        k += 1
    lo, hi = atanh_bound((x-1)/(x+1))
    return lo-k*L2[1], hi-k*L2[0]


def q_upper(x):
    # Taylor through odd degree 19 bounds exp(-dx) from below.
    q = 1 - sum((-d*x)**j/factorial(j) for j in range(20))
    scale = 10**10
    return F(-(-q*scale//1), scale)


def exponent(x):
    y, z = 2*x, 1-3*x
    assert d*z > 2
    return -sum(w*log_bounds(w)[0] for w in (x,y,z)) + y*log_bounds(q_upper(x))[1] - d*x*z


def check_constants():
    step = F(1,400)
    grid = [beta+i*step for i in range(69)]
    assert grid[-1] == alpha+beta
    vals = list(map(exponent, grid))
    assert max(vals) < -F(16, 10000)
    # F'' >= -5/x -9/(1-3x)+6d by 2*sinh(u/2) >= u
    assert -5/beta -9/(1-3*grid[-1])+6*d >= -700
    assert max(vals)+700*step*step/8 < -F(1,1000)
    assert alpha*(1-beta)/2 > rho
    assert sum(F(7**j,factorial(j)) for j in range(20)) > 1000
    slope = F(999,1000)*rho
    z = F(1,119)
    margin = slope*(12-d) - (z-z*z/2+z**3/3) - F(7*12,3000000)
    assert margin > F(1,40000) and slope > F(1,12)+F(7,3000000)
    print("Grid nodes", len(grid), "worst at", grid[vals.index(max(vals))])
    print("Upper bound F at nodes < -0.0016, whole interval < -0.001")
    print("Closing density >", rho, "exponential margin > 1/40000")

def edge(u,v):
    return (u,v) if u < v else (v,u)


def path_edges(p):
    return {edge(u,v) for u,v in zip(p,p[1:])}


def cycle_edges(p):
    return path_edges(p+(p[0],))


def rotations(p, red, pivots, forbidden=frozenset()):
    """Fix p[0]. Retain a representative path for every reachable end."""
    seen = {p}
    queue = deque([p])
    rep = {}
    while queue:
        w = queue.popleft()
        assert forbidden <= path_edges(w)
        v = w[-1]
        rep.setdefault(v,w)
        for i,h in enumerate(w[:-2]):
            if h not in pivots or edge(h,v) not in red:
                continue
            w1 = w[:i+1]+w[i+1:][::-1]
            if w1 not in seen:
                seen.add(w1)
                queue.append(w1)
    T = set(rep)
    adj = {j for u in T for j in pivots-T if edge(u,j) in red}
    path_nbr = {j for u in T for j in p if edge(u,j) in path_edges(p)}
    assert adj <= path_nbr and len(adj) < 2*len(T)
    return rep


def rank(ns):
    rows = {}
    for x in ns:
        while x:
            bit = x.bit_length()-1
            if bit not in rows:
                rows[bit] = x
                break
            x ^= rows[bit]
    return len(rows)


def family(items):
    for mask in range(1 << len(items)):
        yield {e for i,e in enumerate(items) if (mask >> i) & 1}


def check_one_cycle(n):
    v = tuple(range(n))
    sides = cycle_edges(v)
    all_edges = tuple(combinations(v,2))
    chords = sorted(set(all_edges)-sides)
    bit = {e:1<<i for i,e in enumerate(all_edges)}
    def word(edges):
        return sum(bit[e] for e in edges)
    C = word(sides)
    hams = [word(cycle_edges((0,)+perm))
            for perm in permutations(v[1:]) if perm[0] < perm[-1]]
    tot = Counter()
    for extra in family(chords):
        red = sides | extra
        red_mask = word(red)
        tot["red"] += 1
        ends = []
        certificates = {}
        for i in v:
            # Last vertex = i+1 modulo n, a bijection of the starting vertices.
            p = tuple((i-j)%n for j in v)
            r = rotations(p,red,set(v))
            ends.append(set(r))
            assert (i+1)%n in r
            for j,w in r.items():
                pair = edge(i,j)
                if pair not in red:
                    cert = word(cycle_edges(w))
                    assert cert in hams and (cert & ~red_mask) == bit[pair]
                    certificates[pair] = cert
        for ind in family(v):
            T = set().union(*(ends[i] for i in ind))
            assert len(T) >= len(ind)
            ext = {j for i in T for j in set(v)-T if edge(i,j) in red}
            assert all((j-1)%n in T or (j+1)%n in T for j in ext)
            tot["unions"] += 1
        base = [h ^ C for h in hams if not (h & ~red_mask)]
        r0 = rank(base)
        assert rank(base+[c ^ C for c in certificates.values()]) == r0+len(certificates)
        for blue in family(sorted(certificates)):
            full = red_mask | word(blue)
            new = [h ^ C for h in hams if not (h & ~full)]
            assert rank(new) >= r0+len(blue)
            tot["blue"] += 1
    print("n",n,"red hosts, unions, completions",tot["red"],tot["unions"],tot["blue"])


def protected(n=7):
    v = tuple(range(n))
    C = cycle_edges(v)
    outside = {0}
    S = set(v)-outside
    J = S-{1,n-1}
    all_edges = set(combinations(v,2))
    fixed = {e for e in C if 0 in e}
    cnt = pairs = 0
    for extra in family(sorted({e for e in all_edges-C if 0 not in e})):
        red = C | extra
        for s,t in combinations(sorted(J),2):
            if (s,t) in C:
                continue
            p = v[s:]+v[:s]
            i = p.index(t)
            dummy = n
            aug = p[:i][::-1]+(dummy,)+p[i:]
            piv = J-{s,t}
            locked = fixed | {(s,dummy),(t,dummy)}
            r = rotations(aug,red,piv,locked)
            assert set(r) <= S
            for w in r.values():
                rs = rotations(w[::-1],red,piv,locked)
                assert set(rs) <= S
                for u in rs.values():
                    e = edge(u[0],u[-1])
                    w0 = u[u.index(dummy)+1:]+u[:u.index(dummy)]
                    assert set(w0) == set(v) and edge(w0[0],w0[-1]) == (s,t)
                    assert fixed <= path_edges(w0) <= red | {e}
                    pairs += 1
            cnt += 1
    print("Protected start paths and prescribed-end outcomes",cnt,pairs)


def transfer(n=5):
    # Absent, red and blue have integer masses 2,1,1. Conditional on the
    # uncoloured graph, each retained edge is therefore fair and independent.
    v = tuple(range(n))
    edges = list(combinations(v,2))
    num = 1 << len(edges)
    bit = {e:1<<i for i,e in enumerate(edges)}
    hams = [sum(bit[e] for e in cycle_edges((0,)+p))
            for p in permutations(v[1:]) if p[0] < p[-1]]
    def statistics(g):
        ts = [z for z in hams if not (z & ~g)]
        a = rank([z ^ ts[0] for z in ts]) if ts else -1
        delta = min(sum(1 for e in edges if i in e and g & bit[e]) for i in v)
        return ts,a,delta
    tab = [statistics(g) for g in range(num)]
    all_mass = ham_mass = red_ham_mass = total = 0
    # All thresholds min degree >= j are increasing in the red graph.
    A = Counter()
    R = Counter()
    below = Counter()
    plus = Counter()
    for g,(ts,a,_) in enumerate(tab):
        u = 1 << (len(edges)-g.bit_count())
        local = Counter()
        kept = Counter()
        red = g
        while True:
            rr,_,mind = tab[red]
            total += 1
            all_mass += u
            if ts:
                ham_mass += u
            if rr:
                red_ham_mass += u
            for j in range(n):
                if mind < j:
                    A[j] += u
                    if ts:
                        R[j] += u
                else:
                    local[j] += 1
                    if ts and not (ts[0] & ~red):
                        kept[j] += 1
            if ts:
                for k in range(a,1+len(edges)-n):
                    below[k] += u
                    if rr:
                        for j in range(mind+1):
                            plus[j,k] += u
            if red == 0:
                break
            red = (red-1) & g
        if ts:
            assert all((1<<n)*kept[j] >= local[j] for j in range(n))
    assert total == 3**len(edges) and all_mass == 4**len(edges)
    for j in range(n):
        assert F(R[j],ham_mass) <= F(A[j],all_mass)
        for k in range(1+len(edges)-n):
            assert F(below[k],ham_mass) <= (F(A[j],all_mass) +
                         (1<<n)*F(plus[j,k],red_ham_mass))
    print("Thinning, all ternary edge outcomes",total,"conditional ratios OK")



def check_bias(n=5):
    """All Hamiltonian graphs and their signings at n=5, all pivot bases."""
    from math import prod
    v = tuple(range(n))
    edges = list(combinations(v,2))
    N = len(edges)
    bit = {e:1<<i for i,e in enumerate(edges)}
    hams = [sum(bit[e] for e in cycle_edges((0,)+p))
            for p in permutations(v[1:]) if p[0] < p[-1]]
    numer = [(i+2*j)%4 for i,j in edges]  # reversal probabilities numer/6
    theta = F(sum(numer),12)
    U = prod(F(12-r,12) for r in numer)
    hm = eg = pivotal = deficit = tested = bases = 0
    f0 = M = fb = F(0)
    tilt = F(0)
    for g in range(1<<N):
        ts = [t for t in hams if not (t & ~g)]
        if not ts:
            continue
        inds = [i for i in range(N) if g>>i & 1]
        m = len(inds)
        diffs = [t ^ ts[0] for t in ts]
        a = rank(diffs)
        hm += 1
        eg += m
        deficit += m-a
        pivotal += sum(all(t>>i & 1 for t in ts) for i in inds)
        tilt += 1 << sum(0 in edges[i] for i in inds)
        tot = ok = 0
        x = g
        while True:
            w = prod(numer[i] if x>>i & 1 else 6-numer[i] for i in inds)
            tot += w
            values = {(x & t).bit_count()%2 for t in ts}
            direct = (len(values)==1)
            assert direct == all((x & row).bit_count()%2==0 for row in diffs)
            if direct:
                ok += w
            tested += 1
            if not x:
                break
            x = (x-1) & g
        assert tot == 6**m
        mon = F(ok,tot)
        f = prod(F(6-numer[i],6) for i in inds)
        cols = {i:sum(((row>>i)&1)<<j for j,row in enumerate(diffs)) for i in inds}
        fbs = [prod((F(6-numer[i],6) for i in B),start=F(1))
               for B in combinations(inds,a) if rank(cols[i] for i in B)==a]
        assert fbs and f <= mon <= min(fbs)
        f0 += f
        M += mon
        fb += sum(fbs)/len(fbs)
        bases += len(fbs)
    assert 2*eg-N*hm == pivotal
    assert tilt/hm <= F(3,2)**(n-1)*F(4,3)**2
    assert U-2*n*theta/N <= f0/hm <= U
    assert f0 <= M <= fb and (fb-f0)/hm <= F(2*deficit,hm*N)*theta
    print("Unequal biases: hosts, signings, bases",hm,tested,bases)
    print("E f(G), M, E f(B)", f0/hm,M/hm,fb/hm)

if __name__ == "__main__":
    assert __debug__
    check_constants()
    transfer()
    check_bias()
    for n in range(3,7):
        check_one_cycle(n)
    protected()
