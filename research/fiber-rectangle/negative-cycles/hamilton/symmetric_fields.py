"""Recover unlabeled crossing components from permutation-invariant probes.
The inputs to decode() are the normalized energy slopes of orders two and three.
Run python -B symmetric_fields.py in this directory (standard library).
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import prod

from rectangle_energy import submasks, walsh


def table(n, W):
    # Aggregate actual Walsh terms by the two excitation weights, excluding u=v.
    A = [0]*(n+1)
    B = [[0]*(n+1) for _ in range(n+1)]
    assert W[0] > 0 and all(abs(w) in (0, W[0]) for w in W)
    c = [w//W[0] for w in W]
    ind = [i for i, v in enumerate(c) if v and i]
    for u in ind:
        i = u.bit_count()
        A[i] += c[u]**2
        for v in ind:
            if v != u:
                B[i][v.bit_count()] += c[u]*c[v]*c[u ^ v]
    return tuple(A), tuple(map(tuple, B))


def settings(n):
    return ([(a, 0) for a in range(2*n-1)]
            + [(a, b) for b in range(1, n-1) for a in range(n-1-b)])


def measure(A, B, a, b):
    I = range(1, len(A))
    d = [i*(1+i*a+i*i*b) for i in range(len(A))]
    second = sum((F(A[i], d[i]) for i in I), F(0))
    third = sum((F(B[i][j], d[i]*d[j]) for i in I for j in I), F(0))
    return second, third


def choose(z, k):
    x = F(1)
    for i in range(k):
        x = x*(z-i)/(i+1)
    return x


def evaluate(values, d, x, y):
    # Interpolate a total-degree d polynomial from its nonnegative triangular grid.
    # Univariate input is represented by y=0 with no other rows.
    ans = F(0)
    row = dict(values)
    for j in range(d+1 if y else 1):
        t = [row[i, 0] for i in range(d-j+1)]
        for i in range(d-j+1):
            ans += choose(x, i)*choose(y, j)*t[0]
            t = [u-v for v, u in zip(t, t[1:])]
        if y:
            row = {(a, b): row[a, b+1]-v for (a, b), v in row.items() if (a, b+1) in row}
    return ans


@lru_cache(None)
def recover(n, observations):
    I = range(1, n+1)
    samples = dict(zip(settings(n), observations))
    assert len(samples) == n*(n+1)//2
    p2, p3 = {}, {}
    for a in range(2*n-1):
        d = prod((1+i*a) for i in I)
        u, v = samples[a, 0]
        p2[a, 0] = d*u
        p3[a, 0] = d*d*v
    A, B = [0]*(n+1), [[0]*(n+1) for _ in range(n+1)]
    for i in I:
        x = F(-1, i)
        t = prod((1+k*x) for k in I if k != i)
        A[i] = i*evaluate(p2, n-1, x, 0)/t
        B[i][i] = i*i*evaluate(p3, 2*n-2, x, 0)/(t*t)
    rest = {}
    for (a, b), (_, v) in samples.items():
        if a+b <= n-2:
            L = [1+i*a+i*i*b for i in range(n+1)]
            v -= sum(B[i][i]/(i*L[i])**2 for i in I)
            rest[a, b] = v*prod(L)
    for i, j in combinations(I, 2):
        x, y = F(-i-j, i*j), F(1, i*j)
        t = prod((1+k*x+k*k*y) for k in I if k not in (i, j))
        B[i][j] = B[j][i] = i*j*evaluate(rest, n-2, x, y)/(2*t)
    return tuple(A), tuple(map(tuple, B))


def trim(a):
    while len(a) > 1 and not a[-1]:
        a.pop()
    return a


def divmod_poly(a, b):
    a = trim(list(a))
    b = trim(list(b))
    q = [F(0)]*max(1, len(a)-len(b)+1)
    while any(a) and len(a) >= len(b):
        k = len(a)-len(b)
        q[k] = F(a[-1], b[-1])
        for i, v in enumerate(b):
            a[i+k] -= q[k]*v
        trim(a)
    return trim(q), trim(a)


def change(a):
    # (1+u)^n a((1-u)/(1+u)) in ascending order.
    n = len(a)-1
    out = [F(0)]*(n+1)
    for j, v in enumerate(a):
        p = [F(v)]
        for k in range(n):
            s = 1-2*(k < j)
            p = [x+s*y for x, y in zip(p+[0], [0]+p)]
        out = [x+y for x, y in zip(out, p)]
    return trim(out)


def decode(n, observations):
    A, B = recover(n, observations)
    f = change([1]+list(A[1:]))
    R = [A[1]]+list(B[1][1:])
    R[1] += A[1]  # restore the omitted diagonal
    g = change(R)
    polynomial, _ = divmod_poly(g, f)
    f = [v/f[0] for v in f]
    if A[1] == 0:
        if any(A[2:]):
            return ("cycle", n)
        return ("paths", (1,)*n)
    sizes = []
    while len(f) > 1:
        a = next(i for i in range(1, len(f)) if f[i])
        f, rem = divmod_poly(f, [1]+[0]*(a-1)+[1])
        assert not any(rem)
        sizes.append(2*a-1)
    for j in range(1, len(polynomial)):
        m = (polynomial[j]-(polynomial[j+1:j+2] or [0])[0])/2
        assert m >= 0 and m == int(m)
        sizes.extend([2*j]*int(m))
    assert sum(sizes) == n
    return ("paths", tuple(sorted(sizes)))


def truth(n, E):
    if len(E) == n:
        return ("cycle", n)
    sets = [{i} for i in range(n)]
    for a, b in E:
        first, second = [S for S in sets if a in S or b in S]
        sets.remove(second)
        first.update(second)
    return ("paths", tuple(sorted(map(len, sets))))


@lru_cache(None)
def check_mask(n, E):
    A, B = table(n, walsh(n, E))
    obs = tuple(measure(A, B, a, b) for a, b in settings(n))
    z = decode(n, obs)
    assert recover(n, obs) == (A, B)
    assert z == truth(n, E)
    return z


def check():
    for n in range(3, 9):
        count, shapes, masks = 0, set(), set()
        for split in range(1 << (n-1)):
            cut = sum(1 << i for i in range(n)
                      if (split >> i ^ split >> ((i+1) % n)) & 1)
            for mask in submasks(cut):
                E = tuple((i, (i+1) % n) for i in range(n) if mask >> i & 1)
                shapes.add(check_mask(n, E))
                count += 1
                masks.add(mask)
        print("n", n, "settings", len(settings(n)), "instances", count,
              "masks", len(masks), "types", len(shapes))
    print("Recovered all weight pairs and all component sizes.")


if __name__ == "__main__":
    check()
