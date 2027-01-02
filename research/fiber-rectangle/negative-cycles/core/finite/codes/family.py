"""L_r(a): the bracket numbers for points that are (a+1)-th roots of an arithmetic progression.

Integer polynomial arithmetic only (coefficient lists in a).  See field.py for the derivation.

    g_1 = 1,   g_l = l * sum_{i+k=l} C(l-2,i-1) g_i g_k ( -2a ik - (3a+1)(i-k)^2 )
    h_{1,p} = (p+1)^(b-1) g_{p+1}
    h_{n+1,p} = h_{n,p+1} + sum_j C(p,j) h_{n,j} g_l * 2i [ a((3i+4l)(i+l) + (b-5) l (i+2l)) + (i+2l)(i-l) ]
    (i = n+j, l = p-j+1),      L_r(a) = h_{r,0}.

Usage: python family.py R [b]
"""
import sys
from math import comb, gcd
from functools import reduce


def pmul(x, y):
    out = [0] * (len(x) + len(y) - 1)
    for i, u in enumerate(x):
        if u:
            for j, v in enumerate(y):
                out[i + j] += u * v
    return out


def padd(x, y):
    n = max(len(x), len(y))
    return [(x[i] if i < len(x) else 0) + (y[i] if i < len(y) else 0) for i in range(n)]


def family(R, b=5):
    g = [None, [1]]
    for l in range(2, R + 1):
        s = [0]
        for i in range(1, l):
            k = l - i
            lin = [-(i - k) ** 2, -2 * i * k - 3 * (i - k) ** 2]
            s = padd(s, pmul([comb(l - 2, i - 1)], pmul(pmul(g[i], g[k]), lin)))
        g.append([l * c for c in s])
    h = [[(p + 1) ** (b - 1) * c for c in g[p + 1]] for p in range(R)]
    res = {1: h[0]}
    for n in range(1, R):
        nxt = []
        for p in range(R - n):
            s = h[p + 1]
            for j in range(p + 1):
                i, l = n + j, p - j + 1
                lin = [2 * i * (i + 2 * l) * (i - l),
                       2 * i * ((3 * i + 4 * l) * (i + l) + (b - 5) * l * (i + 2 * l))]
                s = padd(s, pmul([comb(p, j)], pmul(pmul(h[j], g[l]), lin)))
            nxt.append(s)
        h = nxt
        res[n + 1] = h[0]
    return g, res


if __name__ == "__main__":
    R = int(sys.argv[1])
    b = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    g, res = family(R, b)
    print("b =", b)
    print("g_l: sign (-1)^(l-1) on every coefficient:",
          all(all((-1) ** (l - 1) * c >= 0 for c in g[l]) for l in range(1, R + 1)))
    print("r | L_r(1) | order of vanishing at a=0 | content | signs of the remaining coefficients (low to high)")
    for r in range(2, R + 1):
        p = res[r]
        while p and p[-1] == 0:
            p = p[:-1]
        v = next(i for i, c in enumerate(p) if c)
        q = p[v:]
        cont = reduce(gcd, q)
        signs = "".join("+" if c > 0 else "-" if c < 0 else "0" for c in q)
        print(r, sum(p), v, cont, signs)
        if r <= 9:
            print("   ", [c // cont for c in q])
