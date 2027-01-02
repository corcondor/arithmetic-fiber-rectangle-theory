"""Rank-two fibres, sharp equality, and local exchanges. Python 3.10+.

The checks use only the standard library. The word enumeration and the
direct spectral moments do not evaluate the closed formula under test.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, gcd, isqrt, perm, prod


def f(r, a):
    return Q(a*(r-a), r-1)


def w(r, a, j):
    return Q(perm(a, j)*perm(r-a, j), perm(r, 2*j))


def unit(r, s, k):
    return perm(r-1, k-1)*perm(s-1, k-1)


def count(r, s, a, b, k):
    assert 2 <= k <= min(r, s)
    m = Q(1)
    for j in range(1, k//2+1):
        nc = Q(k*comb(k-j, j), k-j)
        assert nc.denominator == 1
        m += nc*(-4)**j*w(r, a, j)*w(s, b, j)
    result = Q(perm(r, k)*perm(s, k), 4*k)*(1-m)
    assert result.denominator == 1
    return int(result)


def by_words(k):
    """Classify binary labels on an oriented walk, weighting afterwards."""
    words = list(product(range(2), repeat=k))
    bins = Counter()
    for x in words:
        # Edge signs on the two sides of the column position.
        d = [x[i] ^ x[(i+1) % k] for i in range(k)]
        for y in words:
            if sum(u*v for u, v in zip(d, y)) % 2:
                bins[sum(x), sum(y)] += 1
    return bins


def number(bins, r, s, a, b, k):
    total = sum(num*perm(a, u)*perm(r-a, k-u)*perm(b, v)*perm(s-b, k-v)
                for (u, v), num in bins[k].items())
    assert total % (2*k) == 0
    return total//(2*k)


def examples():
    bins = {k: by_words(k) for k in range(2, 9)}
    checks = 0
    for r in range(2, 9):
        for s in range(r, 12):
            for a in range(r//2+1):
                for b in range(s//2+1):
                    for k in range(2, r+1):
                        assert count(r, s, a, b, k) == number(bins, r, s, a, b, k)
                        checks += 1
    print("Oriented binary word checks:", checks)
    for r, s, a, b, h, l in [(6, 11, 1, 2, 3, 1), (15, 16, 1, 6, 7, 1),
                              (19, 31, 6, 6, 9, 5)]:
        print("K", r, s, "rectangles", (a, b), (h, l))
        for k in range(2, r+1):
            x = count(r, s, a, b, k)
            y = count(r, s, h, l, k)
            if k <= 8:
                assert x == number(bins, r, s, a, b, k)
                assert y == number(bins, r, s, h, l, k)
            if r in (6, 15):
                assert x == y == f(r, h)*unit(r, s, k)
            elif k <= 5:
                assert x == y
            elif k == 6:
                assert x-y == 7188480000
            if k <= 6:
                print("  length", 2*k, x, y)


def all_tables(r, s):
    """Fix the first row and column by switching. No rank assumption."""
    # Precompute each simple circle as a bit mask, retaining multiplicities.
    bits = [[(1 << ((i-1)*(s-1)+j-1) if i*j else 0)
             for j in range(s)] for i in range(r)]
    hist = []
    for k in range(2, r+1):
        h = [0]*(1 << ((r-1)*(s-1)))
        for sub in combinations(range(r), k):
            for tail in permutations(sub[1:]):
                row = sub[:1]+tail
                for col in permutations(range(s), k):
                    if col[0] > col[-1]:
                        continue
                    x = 0
                    for i, j in enumerate(col):
                        x ^= bits[row[i]][j] ^ bits[row[(i+1) % k]][j]
                    h[x] += 1
        total = sum(h)
        assert total == perm(r, k)*perm(s, k)//(2*k)
        # Orthogonality on independent edge signs.
        stride = 1
        while stride < len(h):
            for p in range(0, len(h), 2*stride):
                for i in range(p, p+stride):
                    u, v = h[i], h[i+stride]
                    h[i], h[i+stride] = u+v, u-v
            stride *= 2
        hist.append([(total-x)//2 for x in h])
    den = [unit(r, s, k) for k in range(2, r+1)]
    rec = stars = 0
    for mask, nums in enumerate(zip(*hist)):
        rows = [0]+[(mask >> (i*(s-1))) & ((1 << (s-1))-1) for i in range(r-1)]
        rect = len(set(rows)) <= 2
        a = sum(x != 0 for x in rows)
        b = max(rows).bit_count()
        star = rect and min(a, r-a, b, s-b) <= 1
        rec += rect
        stars += star
        assert (nums[0]*den[1] == nums[1]*den[0]) == rect
        for k in range(4, r+1):
            diff = nums[0]*den[k-2]-nums[k-2]*den[0]
            assert diff >= 0 and (diff == 0) == star
        if rect:
            assert tuple(count(r, s, a, b, k) for k in range(2, r+1)) == nums
    print("All normalized", (r, s), "tables", len(hist[0]), "rank <= 2", rec,
          "including trivial and stars", stars)


def fibres():
    common = defaultdict(list)
    first = None
    total = collisions = 0
    for s in range(4, 81):
        intersect = defaultdict(list)
        for b in range(2, s//2+1):
            y = f(s, b)
            for r, a in common[y]:
                intersect[r].append((a, b))
            common[y].append((s, b))
        for r in range(4, s+1):
            if first is None and len(intersect[r]) >= 2:
                first = r, s, intersect[r]
            book = defaultdict(list)
            for a in range(1, r//2+1):
                x = a*(r-a)
                for b in range(a if r == s else 1, s//2+1):
                    y = b*(s-b)
                    # Clear denominators. First, second and third diagonal coefficients.
                    key = (x*y, (x-r+1)*(y-s+1))
                    if r >= 6:
                        key += (key[1]*(x-2*r+4)*(y-2*s+4),)
                    book[key].append((a, b))
                    total += 1
            for a in book.values():
                assert len(a) <= 2
                if len(a) == 2:
                    collisions += 1
                    assert r < s and a[0][0] == a[1][1] == 1 and a[0][1] < a[1][0]
    assert first == (19, 31, [(6, 5), (9, 6)])
    print("First two nonunit shared levels:", first)
    print("Nontrivial rectangle classes, sides 4..80:", total, "double fibres:", collisions)


def arithmetic():
    for j in range(1, 151):
        d = j*(j+1)
        u = v = 1
        for step in range(1, 9):
            u, v = (2*j+1)*u+2*d*v, 2*u+(2*j+1)*v
            assert u*u-d*v*v == 1-d
            assert u & 1 and v & 1
            r = (v+1)//2
            b = (u-2*j*(r-1)+1)//2
            assert f(r, b) == f(r+1, b-j)
            if step == 2:
                assert r == (2*j+1)*(2*j+3)
                assert b == 2*j*j+4*j+1 and f(r, b) == (j+1)**2
            if step >= 2:
                assert 2*(j+1) <= isqrt(r+1) and 2 <= b-j < b <= r//2
        b = 3+j
        r = b*(b-1)
        s = 1+(b-1)*(b-2)*(r-1)
        assert f(r, b) == f(s, b-1)
    hits = 0
    for r in range(4, 1400):
        row = {a*(r+1-a)//r: a for a in range(2, (r+1)//2+1) if a*(a-1) % r == 0}
        for b in range(2, r//2+1):
            t, rem = divmod(b*(r-b), r-1)
            if rem or t not in row:
                continue
            j = b-row[t]
            assert j > 0 and r >= (2*j+1)*(2*j+3)
            hits += 1
    print("150 offsets with eight steps and 150 sharp sizes OK")
    print("Adjacent-side star collisions through r = 1399:", hits)


def local(r, s, a, b):
    """Direct action on injections, without building a dense matrix."""
    z = perm(s, r)
    m = f(r, a)*f(s, b)
    lin = [0]*r
    sq = [0]*r
    for J in permutations(range(s), r):
        val = (-1)**sum(u < b for u in J[:a])
        for i in range(r):
            h = 0
            for j in range(r):
                if i == j:
                    continue
                K = list(J)
                K[i], K[j] = K[j], K[i]
                other = (-1)**sum(u < b for u in K[:a])
                h += (val-other)//2
            lin[i] += val*h
            sq[i] += h*h
    L = Q(4*m, r*s)
    expected = [Q(L*r, 2*a)]*a+[Q(L*r, 2*(r-a))]*(r-a)
    p = [Q(y, (r-1)*z) for y in lin]
    assert p == expected
    t = Q(sum(v*v-Q(d, z*(r-1)**2) for v, d in zip(p, sq)), r)
    assert t == 4*m*m/(s*s*a*(r-a))-Q((r+2)*L, 4*(r-1))
    return t


def central_words(r, s, a, b):
    # f(J) depends on w_i = 1{J(i) in the exceptional columns}.
    assert min(a, b) == 1
    z = perm(s, r)
    weights = {w: perm(b, sum(w))*perm(s-b, r-sum(w)) for w in product([0, 1], repeat=r)}
    psi = {w: (-1)**sum(w[:a]) for w in weights}
    W = Q(4*(r-1)*f(r, a)*f(s, b), r*s)
    assert sum(weights.values()) == z
    for k in range(2, r+1):
        cycles = []
        for I in combinations(range(r), k):
            for P in permutations(I[1:]):
                row = I[:1]+P
                permu = list(range(r))
                for i in range(k):
                    permu[row[i]] = row[i-1]
                cycles.append(permu)
        lam = 1-Q(k, r-1)
        v = psi.copy()
        for step in range(1, 6):
            v = {w: sum(v[tuple(w[i] for i in p)] for p in cycles)
                 for w in weights if weights[w]}
            value = Q(sum(weights[w]*psi[w]*v[w] for w in v), z*len(cycles)**step)
            assert value == 1-W+W*lam**step


def energies():
    checks = 0
    for r in range(3, 6):
        for s in range(r, 8):
            for a in range(1, r//2+1):
                for b in range(1, s//2+1):
                    local(r, s, a, b)
                    checks += 1
    print("Direct row perturbations on injections:", checks)
    for x in [(6, 11, 1, 2), (6, 11, 3, 1), (5, 6, 2, 1), (5, 6, 1, 3)]:
        central_words(*x)
    print("Central cycle exchanges, moments one through five OK")
    # K_15,16 has a much larger state space. Sum all words for a row
    # conditioned on membership in the exceptional set, using p_i only.
    M = 4
    def square(a):
        r, s = 15, 16
        return sum(Q(2*M, s*(a if i < a else r-a))**2 for i in range(r))/r
    assert square(1)-square(7) == Q(3, 224)
    print("K_15,16 averaged quadratic coefficient difference:", square(1)-square(7))



def many(m):
    """One host with binom(m,floor(m/2))^2 distinct double fibres."""
    # Hand list for the small demonstrations. The proof uses a growing interval.
    primes = [13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71,
              73, 79, 83, 97, 101]
    assert m <= 10
    assert all(all(z % p for p in range(2, isqrt(z)+1)) for z in primes)
    top = bot = 1
    choices = []
    for i in combinations(primes[:m], m//2):
        for j in combinations(primes[m:2*m], m//2):
            P, Q0 = prod(i), prod(j)
            a = next(x for x in [1, 5, 7, 11] if (x*P-Q0) % 8 == 0)
            A, B = a*P, Q0
            while A < B:
                A *= 89
            while 4*A > 5*B:
                B *= 9
            for steps in range(26):
                if 4*A > 5*B:
                    break
                A, B = 89*A, 81*B
            assert 5*B < 4*A and 2*A < 3*B and (A-B) % 8 == 0
            top = top//gcd(top, A)*A
            bot = bot//gcd(bot, B)*B
            choices.append((A, B))
    assert gcd(top, bot) == 1
    # 2R = -1 mod top, 2R = 1 mod bot.
    R = ((-pow(2, -1, top)) % top)
    R += top*((1-2*R)*pow(2*top, -1, bot) % bot)
    R += top*bot
    r, s = R+1, 4*R+1
    levels = set()
    for A, B in choices:
        h = (2*R-1)*A//B
        k = 3*(2*R+1)*B//A
        assert h*k == 3*(4*R*R-1)
        assert (k-h) % 4 == 0 and (h+k) % 2 == 0
        x, y = (k-h)//4, (k+h)//2
        assert (r-x) % 2 == (s-y) % 2 == 0
        b, a = (r-x)//2, (s-y)//2
        assert 2 <= a < b <= r//2 and f(r, b) == f(s, a)
        levels.add(b)
    assert len(levels) == comb(m, m//2)**2
    print("Constructed", len(levels), "different double fibres, r =", r, "s =", s)

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    examples()
    for r, s in [(3, 4), (4, 4), (4, 5), (4, 6), (5, 5)]:
        all_tables(r, s)
    fibres()
    arithmetic()
    energies()
    for m in (4, 8, 10):
        many(m)
