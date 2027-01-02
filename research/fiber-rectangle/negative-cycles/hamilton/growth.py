"""Check growth.tex and its finite counting identities. Python 3.10+.
All graph calculations use integer counts or exact fractions.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, factorial

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def edge(u,v):
    return (u,v) if u < v else (v,u)


def circle(seq):
    return frozenset(edge(u,v) for u,v in zip(seq,seq[1:]+seq[:1]))


def tours(n):
    for tail in permutations(range(1,n)):
        if tail[0] < tail[-1]:
            yield circle((0,)+tail)


def overlaps(n):
    mark = circle(tuple(range(n)))
    h = factorial(n-1)//2
    hist = Counter(len(T & mark) for T in tours(n))
    assert sum(hist.values()) == h
    for k in range(n+1):
        count = sum(comb(j,k)*m for j,m in hist.items())
        if k == n:
            exact = 1
        elif k == 0:
            exact = h
        else:
            # A k-subset of the circle with j nonempty runs. Contract runs.
            # Orient each of them and divide by reversal, also for 1 or 2 units.
            exact = 0
            for j in range(1,min(k,n-k)+1):
                sets, rem = divmod(n*comb(k-1,j-1)*comb(n-k-1,j-1), j)
                assert rem == 0
                exact += sets*2**(j-1)*factorial(n-k-1)
        assert count == exact
        assert count*2 <= 2**(k+1)*factorial(n)//factorial(k)
    for p in (F(1,n), F(1,3), F(3,4), F(1)):
        direct = sum(m*p**(-j) for j,m in hist.items())
        power = sum((1/p-1)**k*sum(comb(j,k)*m for j,m in hist.items())
                    for k in range(n+1))
        assert direct == power
        assert direct <= factorial(n)*sum((2/p)**k/factorial(k) for k in range(n+1))
    print("intersection",n,"tours",h,"coefficients",n+1)


def cycles(pi):
    seen = set()
    runs = []
    for i in range(len(pi)):
        if i not in seen:
            seq = []
            x = i
            while x not in seen:
                seen.add(x)
                seq.append(x)
                x = pi[x]
            runs.append(tuple(seq))
    return runs


def cycle_numbers(n):
    # Compare the full generating polynomial to the insertion rule.
    hist = Counter(len(cycles(pi)) for pi in permutations(range(n)))
    coeff = [1]
    for x in range(n):
        coeff = [i*x+j for i,j in zip(coeff+[0],[0]+coeff)]
    assert [hist[j] for j in range(n+1)] == coeff
    assert sum(coeff) == factorial(n)
    print("cycles",n,"permutations",sum(coeff),"coefficients",n+1)


def regular():
    # Every square bipartite graph of order <= 3, including empty instances.
    checks = 0
    cuts = 0
    for n in range(1,4):
        v = tuple(range(n))
        e = list(product(v,repeat=2))
        perms = [frozenset(zip(v,pi)) for pi in permutations(v)]
        allsets = [set(s) for k in range(n+1) for s in combinations(v,k)]
        for word in range(1 << (n*n)):
            G = {x for i,x in enumerate(e) if (word>>i)&1}
            perm = [p for p in perms if p <= G]
            for r in range(1,n+1):
                # max flow criterion versus unions of disjoint matchings
                ok = True
                for X in allsets:
                    for Y in allsets:
                        if len(X) > len(Y):
                            cuts += 1
                            if sum(u in X and w not in Y for u,w in G) < r*(len(X)-len(Y)):
                                ok = False
                exists = any(len(set().union(*family)) == n*r
                             for family in combinations(perm,r))
                assert ok == exists
                if ok:
                    assert len(perm)*n**n >= factorial(n)*r**n
                checks += 1
    print("regular factors",checks,"cut tests",cuts)


def orientations(n):
    # The fixed directed mark is 0,1,...,n-1. Count every acceptable cover
    # across all absent/forward/reverse assignments on the remaining pairs.
    v = tuple(range(n))
    C = circle(v)
    chords = [e for e in combinations(v,2) if e not in C]
    code = {e:i for i,e in enumerate(chords)}
    succ = tuple((i+1)%n for i in v)
    by_size = Counter()
    directed = []
    for pi in permutations(v):
        if any(pi[i] == i or pi[i] == (i-1)%n or pi[pi[i]] == i for i in v):
            continue
        A = frozenset(i for i in v if pi[i] != succ[i])
        assert {pi[i] for i in A} == {succ[i] for i in A}
        assert all(len(run)>=3 for run in cycles(pi))
        plus = minus = 0
        for i in A:
            j = pi[i]
            bit = 1 << code[edge(i,j)]
            if i < j:
                plus |= bit
            else:
                minus |= bit
        assert plus & minus == 0 and (plus|minus).bit_count() == len(A)
        directed.append((A,plus,minus,len(cycles(pi))))
    r = len(chords)
    # For every host, tally all orientations. For a given host and A
    # each eligible directed factor must be visible a fraction 2^(-|A|).
    tests = 0
    for S in range(1<<r):
        admissible = [(A,plus,minus,k) for A,plus,minus,k in directed
                      if (plus|minus)&~S == 0]
        expected = Counter((A,k) for A,_,_,k in admissible)
        actual = Counter()
        flip = S
        while True:
            by_size[S.bit_count()] += 1
            for A,plus,minus,k in admissible:
                if (plus&flip)==plus and not (minus&flip):
                    actual[A,k] += 1
            if not flip:
                break
            flip = (flip-1)&S
        assert set(actual) == set(expected)
        for (A,k),count in expected.items():
            assert actual[A,k]*(1<<len(A)) == count*(1<<S.bit_count())
            tests += 1
    assert sum(by_size.values()) == 3**r
    print("orientation",n,"states",sum(by_size.values()),"groups",tests)


def rotations(n):
    # A canonical path, all auxiliary edge sets, all allowed pivot sets.
    v = tuple(range(n))
    bit = {e:1<<i for i,e in enumerate(combinations(v,2))}
    tests = growth = 0
    for R in range(1<<len(bit)):
        neighbors = [0]*n
        for (i,j),mark in bit.items():
            if mark & R:
                neighbors[i] |= 1<<j
                neighbors[j] |= 1<<i
        for J in range(1<<n):
            front = {v}
            found = set(front)
            ends = 1<<(n-1)
            while front:
                nxt = set()
                for seq in front:
                    for i,u in enumerate(seq[:-2]):
                        if (1<<u) & J & neighbors[seq[-1]]:
                            q = seq[:i+1]+seq[i+1:][::-1]
                            if q not in found:
                                nxt.add(q)
                new_ends = ends
                for q in nxt:
                    new_ends |= 1<<q[-1]
                ext = 0
                for i in v:
                    if (1<<i) & ends:
                        ext |= neighbors[i]
                ext &= J & ~ends
                assert ext & ~(new_ends|(new_ends<<1)|(new_ends>>1)) == 0
                assert ext.bit_count() <= 3*new_ends.bit_count()
                tests += 1
                growth += int(ends != new_ends)
                found.update(nxt)
                front = nxt
                ends = new_ends
    print("rotation",n,"layers",tests,"larger end sets",growth)

def entropy(n):
    # At one vertex, enumerate all exposure orders relative to the chosen
    # outgoing arc. Compare the exact conditional means used in Jensen.
    # Check every label-preserving Hamiltonian graph obtained by adding chords.
    C = circle(tuple(range(n)))
    chords = [e for e in combinations(range(n),2) if e not in C]
    masks = [sum(1<<i for i,e in enumerate(chords) if e in T) for T in tours(n)]
    tv = list(tours(n))
    tests = 0
    rows = set()
    for S in range(1<<len(chords)):
        active = [T for T,M in zip(tv,masks) if M & ~S == 0]
        h = len(active)
        used = Counter(e for T in active for e in T)
        assert sum(used.values()) == n*h
        for i in range(n):
            counts = tuple(sorted(used[edge(i,j)] if i != j else 0 for j in range(n)))
            assert sum(counts) == 2*h
            rows.add(counts)
    for counts in sorted(rows):
        tot = sum(counts)
        for j in range(n):
            if not counts[j]:
                continue
            others = set(range(n))-{j}
            for k in range(n):
                total = sum(counts[j]+sum(counts[i] for i in tail)
                            for tail in combinations(others,k))
                assert (n-1)*total == comb(n-1,k)*((n-1)*counts[j]+k*(tot-counts[j]))
                tests += 1
    print("exposure",n,"distinct rows",len(rows),"means",tests)


def slice_moments(n):
    # All hosts containing the mark up to order 5. Check the first and
    # second sign moments for sampling without replacement, plus odd incidences.
    v = tuple(range(n))
    C = circle(v)
    e = list(combinations(v,2))
    chords = [x for x in e if x not in C]
    def mask(seq):
        return sum(1<<e.index(x) for x in seq)
    tv = list(map(mask,tours(n)))
    tests = 0
    for st in range(1<<len(chords)):
        G = C | {z for i,z in enumerate(chords) if (st>>i)&1}
        T = [t for t in tv if t & ~mask(G) == 0]
        h,m = len(T),len(G)
        freq = Counter((t^u).bit_count() for t in T for u in T)
        for s in range(m+1):
            def K(t):
                return sum((-1)**j*comb(t,j)*comb(m-t,s-j) for j in range(s+1))
            vals = []
            hits = odd = 0
            for F0 in combinations(G,s):
                w = mask(F0)
                a = [(w&t).bit_count() for t in T]
                hits += sum(a)
                neg = sum(i%2 for i in a)
                odd += neg
                vals.append(h-2*neg)
            assert sum(vals) == h*K(n)
            assert sum(x*x for x in vals) == sum(k*K(t) for t,k in freq.items())
            assert m*hits == comb(m,s)*s*n*h
            assert 0 <= (hits-odd)*m*(m-1) <= comb(m,s)*h*s*(s-1)*n*(n-1)
            tests += 1
    print("slice",n,"hosts",1<<len(chords),"sign moments",tests)


if __name__ == "__main__":
    for n in range(3,10):
        overlaps(n)
    for n in range(3,9):
        cycle_numbers(n)
    regular()
    for n in range(3,7):
        orientations(n)
        entropy(n)
    for n in range(3,6):
        rotations(n)
        slice_moments(n)
