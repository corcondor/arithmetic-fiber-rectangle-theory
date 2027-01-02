"""Exact projected lattice and finite lower bounds for a vertex cover.

Integer and rational arithmetic. Small cases use independent signed-cycle DP
and integral row reduction; larger cases need only cyclic groups of order <=4k.
"""
from math import gcd, factorial, comb, perm
from itertools import combinations
from collections import Counter
import sys

from cover import divisor, direct
from tail_steps import calc, bounds, tail_g
from ncv_spacing import exponent_complete

if not __debug__:
    raise RuntimeError("Run without -O")


def pathentry(n, i, s, j):
    if not i < j <= n-s:
        return 0
    return (1 << (i+s-1))*perm(n-i-s-1, j-i-1)


def original(n, i, p, j):
    if j < i+p:
        return 0
    return (1 << (i+p-2))*factorial(j-i-1)*comb(n-i-p, j-i-p)


def check_change(n, k):
    for i in range(1, 2*k+1):
        for s in range(min(k, i)):
            for j in range(3, n+1):
                val = sum((-1)**a * (1 << (s-a))*comb(s, a)*original(n, i, a+1, j)
                          for a in range(s+1))
                assert val == pathentry(n, i, s, j)
            for b in range(k):
                val = sum((-1)**v * comb(b, v)*factorial(v)*pathentry(n, i, s, n-v)
                          for v in range(b+1))
                scale = (1 << (i+s-1))*factorial(n-s-i-1)
                assert val == (scale*factorial(s)*(-1)**s if b == s else 0)


def short_pivots(n, k, reverse=False):
    assert n >= 3*k
    order = list(range(3, 2*k+1))
    if reverse:
        order.reverse()
    if not order:
        return {}
    base = [divisor(j, k) for j in order]
    mod = [(1 << (j-1))//g for j, g in zip(order, base)]
    assert max(mod) <= 4*k
    # Compare weighted tail coefficients by ratios in Z_(2).
    # Their odd parts are invertible in every cyclic group below.
    maximum = max(mod)
    rows = []
    for s in range(k):
        last = n-2*k-1-s
        # Divide out the common factorial, then the common power of two.
        a = {i: (1 << (i+s-1))*perm(n-i-1-s, 2*k-i)
             for i in range(s+1, 2*k+1)}
        g = gcd(*a.values())
        assert g*factorial(last) == (1 << s)*tail_g(n, k, s)
        pivot = max(i for i in a if (a[i]//g) & 1)
        inv = pow(a[pivot]//g, -1, maximum)

        def short(i):
            return [(pathentry(n, i, s, j)//b) % m
                    for j, b, m in zip(order, base, mod)]

        v = short(pivot)
        for i in a:
            if i != pivot:
                ratio = ((a[i]//g)*inv) % maximum
                row = [(x-ratio*y) % m for x, y, m in zip(short(i), v, mod)]
                if any(row):
                    rows.append(row)
    # Determine the subgroup on successive coordinates given zero predecessors.
    # Include the multiple that sends the chosen pivot back to zero.
    steps = {}
    for j, b, m in zip(order, base, mod):
        lead = min((v for v in rows if v[0]), key=lambda v: v[0] & -v[0], default=None)
        mod = mod[1:]
        if lead is None:
            g = m
            rows = [v[1:] for v in rows]
        else:
            g = lead[0] & -lead[0]
            inv = pow(lead[0]//g, -1, m//g)
            pivot = [(x*inv) % q for x, q in zip(lead[1:], mod)]
            nxt = []
            for v in rows:
                f, rem = divmod(v[0], g)
                assert not rem
                w = [(x-f*y) % q for x, y, q in zip(v[1:], pivot, mod)] if f else v[1:]
                if any(w):
                    nxt.append(w)
            w = [(x*(m//g)) % q for x, q in zip(pivot, mod)]
            if any(w):
                nxt.append(w)
            rows = nxt
        steps[j] = b*g
        assert (1 << (j-1)) % steps[j] == 0
        assert steps[j] % (1 << exponent_complete(n, j)) == 0
    return steps


def eg(a, b):
    if b == 0:
        return abs(a), (1 if a > 0 else -1), 0
    g, u, v = eg(b, a % b)
    return g, v, u-(a//b)*v


def row_steps(rows):
    """Integral elimination, independent of any normalizations."""
    out = []
    rows = [list(r) for r in rows if any(r)]
    while rows and rows[0]:
        pivot = next(r for r in rows if r[0])
        rows.remove(pivot)
        nxt = []
        for v in rows:
            if v[0]:
                a, b = pivot[0], v[0]
                g, u, w = eg(a, b)
                old = pivot
                pivot = [u*x+w*y for x, y in zip(old, v)]
                v = [(a//g)*y-(b//g)*x for x, y in zip(old, v)]
            if any(v[1:]):
                nxt.append(v[1:])
        out.append(abs(pivot[0]))
        rows = nxt
    return out


def crosscheck(n, k, via_dp=False):
    check_change(n, k)
    order = [n-s for s in range(k)]+list(range(3, 2*k+1))
    if via_dp:
        edges = [e for e in combinations(range(n), 2) if e[0] < k]
        columns = set()
        for mask in range(1 << len(edges)):
            v = direct(n, [e for i, e in enumerate(edges) if (mask >> i) & 1])
            columns.add(tuple(v[j-3] for j in order))
        columns = sorted(columns)
    else:
        columns = [[original(n, i, p, j) for j in order]
                   for i in range(1, 2*k+1) for p in range(1, min(k, i)+1)]
        columns += [[(1 << (u-1)) if j == u else 0 for j in order]
                    for u in range(3, 2*k+1)]
    # Here use unscaled b_j, rather than (n-j)! b_j.
    tails = [(1 << s)*tail_g(n, k, s) for s in range(k)]
    got = row_steps(columns)
    expected = tails + list(short_pivots(n, k).values())
    assert expected == got, (n, k, expected, got)


def verify():
    for n in range(3, 8):
        for k in range(1, n//3+1):
            crosscheck(n, k, True)
    print("Full lattice from signed-cycle DP checked for all covers through n=7.", flush=True)
    count = 0
    for n in range(3, 33):
        for k in range(1, n//3+1):
            crosscheck(n, k)
            count += 1
    print("Independent integral elimination and binomial change checked:", count, flush=True)


def run(n, k, reverse=False):
    steps = short_pivots(n, k, reverse)
    data = list(calc(n, k))
    old = bounds(n, k, data)[2]
    cur = [(j, v, t*(steps[j]//divisor(j, k))) if j <= 2*k else (j, v, t)
           for j, v, t in data]
    new = bounds(n, k, cur)[2]
    scale = sum((steps[j]//divisor(j, k)).bit_length()-1 for j in steps)
    independent = sum(exponent_complete(n, j)-divisor(j, k).bit_length()+1 for j in steps)
    assert scale >= independent >= 0 and new >= old
    print(n, k, old, independent, scale, new, flush=True)


if __name__ == "__main__":
    if "--quick" in sys.argv or "--only" not in sys.argv:
        verify()
    if "--quick" not in sys.argv:
        pairs = [(576, 16), (768, 12), (768, 20), (1024, 16), (1024, 26),
                 (1536, 36), (2048, 32), (2048, 46), (3072, 63), (4096, 58), (4096, 81)]
        print("n k prev_log2 separate_bits joint_bits certified_log2", flush=True)
        for n, k in pairs:
            run(n, k)
    print("PASS")
