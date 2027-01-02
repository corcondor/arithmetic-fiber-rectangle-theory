"""Jets of the interval polynomials at the arithmetic progression.

Points Y_i = i + e*y_i, or any series in e given as a list of coefficients.  All interval polynomials of ../fourth/intervals.md are
computed as truncated power series in e with exact integer coefficients:

    G_l[a,a+l]   = entry of D_A^(l-1) U at E,
    H_{n,p}[a,a+n+p] = entry of D_A^p C_n at E,      P_r = H_{r,0}[0,r].

Python 3.10+, standard library only.
"""
from math import comb
import random
import sys


def mul(f, g, K):
    out = [0] * (K + 1)
    for i, a in enumerate(f):
        if a:
            for j in range(min(len(g), K + 1 - i)):
                out[i + j] += a * g[j]
    return out


def add(f, g):
    return [a + b for a, b in zip(f, g)]


def jets(r, y, K, b=5):
    """Return dictionaries G[(l,a)] and H[(n,p,a)] of series truncated at e^K."""
    def pad(f):
        return (f + [0] * (K + 1))[:K + 1]

    Ys = [pad(list(v)) if isinstance(v, (list, tuple)) else pad([i, v]) for i, v in enumerate(y)]

    def gap(i, j):                      # Y_j - Y_i
        return [c - a for a, c in zip(Ys[i], Ys[j])]

    def Q(i, j):
        return mul(gap(i, j), gap(i, j), K)

    def sub(f, g):
        return [a - c for a, c in zip(f, g)]

    G = {}
    for l in range(1, r + 1):
        for a in range(0, r - l + 1):
            if l == 1:
                G[(l, a)] = pad([1])
                continue
            end = a + l
            s = [0] * (K + 1)
            for k in range(0, l - 1):
                mid = a + k + 1
                t = mul(G[(k + 1, a)], G[(l - 1 - k, mid)], K)
                t = mul(t, sub(Q(a, mid), Q(mid, end)), K)
                s = add(s, [comb(l - 2, k) * c for c in t])
            G[(l, a)] = s
    H = {}
    for p in range(0, r):
        for a in range(0, r - p):
            g = gap(a, a + p + 1)
            w = pad([1])
            for _ in range(b - 1):
                w = mul(w, g, K)
            H[(1, p, a)] = mul(w, G[(p + 1, a)], K)
    for n in range(1, r):
        for p in range(0, r - n):
            M = n + p + 1
            for a in range(0, r - M + 1):
                s = list(H[(n, p + 1, a)])
                for j in range(0, p + 1):
                    i, l = n + j, p - j + 1
                    t1 = mul(H[(n, j, a)], G[(l, a + i)], K)
                    t1 = mul(t1, sub(Q(a + i, a + M), Q(a, a + M)), K)
                    t2 = mul(G[(l, a)], H[(n, j, a + l)], K)
                    t2 = mul(t2, sub(Q(a, a + M), Q(a, a + l)), K)
                    c = comb(p, j)
                    s = add(s, [c * (u + v) for u, v in zip(t1, t2)])
                H[(n + 1, p, a)] = s
    return G, H


def order(f):
    for i, c in enumerate(f):
        if c:
            return i
    return None


def points(d):
    """y_0 = y_1 = 0 and second differences d_1..d_{r-1}."""
    r = len(d) + 1
    return [sum((i - k) * d[k - 1] for k in range(1, i)) for i in range(r + 1)]


if __name__ == "__main__":
    R = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    rng = random.Random(20270103)
    print("r  generic  symmetric  antisymmetric  grid direction (d = 2,...,2): order, coefficient")
    for r in range(2, R + 1):
        K = r + 1
        res = []
        for kind in ("generic", "symmetric", "antisymmetric", "grid"):
            orders = set()
            for trial in range(2 if kind != "grid" else 1):
                d = [rng.randint(-50, 50) for _ in range(r - 1)]
                if kind == "symmetric":
                    d = [d[k] + d[r - 2 - k] for k in range(r - 1)]
                if kind == "antisymmetric":
                    d = [d[k] - d[r - 2 - k] for k in range(r - 1)]
                if kind == "grid":
                    d = [2] * (r - 1)
                _, H = jets(r, points(d), K)
                f = H[(r, 0, 0)]
                orders.add(order(f))
            assert len(orders) == 1, (r, kind, orders)
            res.append(orders.pop())
            if kind == "grid":
                res.append(f[res[-1]] if res[-1] is not None else None)
        print(r, *res, flush=True)
