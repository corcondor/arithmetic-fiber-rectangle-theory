"""Hasse coefficients at frequency 1 for the seven-step argument. Python 3."""
from math import comb

# Work in F_7[t]/(t^5) with truncated integer-polynomial coefficients.
def term(c):
    return [c % 7, 0, 0, 0, 0]


def add(*args):
    return [sum(row) % 7 for row in zip(*args)]


def mul(*args):
    a = term(1)
    for b in args:
        if isinstance(b, int):
            a = [z*b % 7 for z in a]
        else:
            a = [sum(a[j]*b[k-j] for j in range(k+1)) % 7 for k in range(5)]
    return a


def freq(n, varied):
    return [n % 7, int(varied), 0, 0, 0]


def A(i, j):
    # Polarization of (Tu)(T^2u)-2u(T^3u)
    return mul(add(i, j), add(mul(-2, i, i), mul(3, i, j), mul(-2, j, j)))


def M(i, j):
    return mul(i, add(mul(2, i, i), mul(4, i, j), mul(j, j)))


def run(n):
    u, v = [term(1)], [term(1)]
    for k in range(1, n):
        def flow(l, varied):
            i, j = freq(l+1, varied), freq(k-l, False)
            return mul(comb(k-1, l), A(i, j), (v if varied else u)[l], u[k-1-l])
        u.append(mul(4, add(*(flow(l, False) for l in range(k)))))  # 1/2 mod 7
        v.append(add(*(flow(l, True) for l in range(k))))

    c = [mul((k+1)**4, u[k]) for k in range(n)]
    d = [mul(*([freq(k+1, True)]*4), v[k]) for k in range(n)]
    for m in range(1, n+1):
        yield m, c[0][0], d[0]
        cc, dd = [], []
        for k in range(n-m):
            a, b = c[k+1], d[k+1]
            for l in range(k+1):
                w = comb(k, l)
                i, j = freq(m+l, False), freq(k-l+1, False)
                a = add(a, mul(w, M(i, j), c[l], u[k-l]))
                b = add(b, mul(w, M(freq(m+l, True), j), d[l], u[k-l]),
                        mul(w, M(i, freq(k-l+1, True)), c[l], v[k-l]))
            cc.append(a)
            dd.append(b)
        c, d = cc, dd


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    want = {6: (0, 2, 6), 13: (0, 3, 1), 14: (0, 2, 5), 21: (0, 3, 6),
            8: (0, 3, 4), 15: (0, 4, 4)}
    for m, c, d in run(21):
        if m in want:
            print(m, c, d)
            r = next(i for i, val in enumerate(d) if val)
            assert (c, r, d[r]) == want[m]
