"""Finite data for the all-depth slope proof. Python 3.10+. Standard library only."""
from fractions import Fraction as Q
from math import comb, factorial
from itertools import product


def mul(poly, p):
    out = {}
    for (h, c), (t, d) in product(poly.items(), p.items()):
        k = tuple(a+b for a, b in zip(h, t))
        out[k] = out.get(k, 0) + c*d
    return {k: x for k, x in out.items() if x}


def sum_polys(*pairs):
    out = {}
    for sign, p in pairs:
        for k, c in p.items():
            out[k] = out.get(k, 0) + sign*c
    return {k: c for k, c in out.items() if c}


def sub(p, q):
    return sum_polys((1, p), (-1, q))


def prod(*polys):
    out = {(0, 0, 0, 0): 1}
    for p in polys:
        out = mul(out, p)
    return out


def exceptional():
    # Brown coordinates (0,y1,...,y4) in the four successive gaps.
    h = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    y = [{k: 1 for k in h[:i]} for i in range(5)]
    ans = {}
    for i in range(5):
        a, b, c, d, e = y[i:] + y[:i]
        u, v = sub(e, d), sub(c, b)
        f = sub(mul(v, v), mul(u, u))
        first = prod(u, v, f, f, f)
        u, v = sub(c, d), sub(e, d)
        w = sub(u, v)
        z = sum_polys((1, u), (1, v))
        ans = sum_polys((1, ans), (1, first), (-1, prod(sub(a, b), u, v, w, w, z, z, z)))
    return ans


def companion(p):
    r = sub({k+(0,): c for k, c in p.items()}, {(0,)+k: c for k, c in p.items()})
    xsum = {tuple(int(i == j) for i in range(5)): 1 for j in range(5)}
    out = {}
    while r:
        k = max(r)
        assert k[0]
        key = (k[0]-1,)+k[1:]
        out[key] = r[k]
        r = sub(r, mul({key: r[k]}, xsum))
    return out


def jet(p, j=None):
    n = len(next(iter(p)))
    total = 0
    for powers, c in p.items():
        for slot in (range(n) if j is not None else [-1]):
            x = j if slot == 0 else 1
            y = powers[0] - 4 + 2*(slot == 0)
            v = c*x**powers[0]
            for i, d in enumerate(powers[1:], 1):
                a = j if slot == i else 1
                b = d - 4 + 2*(slot == i)
                v *= a**d * (x*b-a*y)
                x, y = x+a, y+b+2
            total += v
    assert total % n == 0
    return total // n


def polynomial_a(i, j, e):
    return -4*i*i + (6-e)*i*j + (e-4)*j*j


def polynomial_b(i, j):
    def term(i, j):
        return i**3*(-4*i+j) - i**2*j*(-3*i+2*j)
    return term(i, j) + term(j, i)


def conv(n, term):
    return sum(comb(n, j)*term(j, n-j) for j in range(n+1))


def half(z):
    assert z % 2 == 0
    return z//2


def companion_data(n):
    # A-flow and first variation with entry x5, as in fourth/mixed_check.py.
    u, y = [1], [1]
    for k in range(1, n):
        u.append(half((k+1)*conv(k-1, lambda i,j: u[i]*u[j]*polynomial_a(i+1,j+1,0))))
        y.append((k+5)*conv(k-1, lambda i,j: y[i]*u[j]*polynomial_a(i+5,j+1,0)))
    assert (u[7] % 7, y[7] % 7) == (4, 6)
    c = [half(conv(k, lambda i,j: u[i]*u[j]*polynomial_b(i+1,j+1))) for k in range(n)]
    d = [conv(k, lambda i,j: y[i]*u[j]*polynomial_b(i+5,j+1)) for k in range(n)]
    result = [(0, 0)]
    for s in range(1, n+1):
        result.append((c[0], d[0]))
        def item(i, j, r, l):
            a = s+1+i+r
            return a*polynomial_a(a,1+j+l,2)
        cd = [c[k+1]-conv(k, lambda i,j: c[i]*u[j]*item(i,j,0,0)) for k in range(n-s)]
        dd = [d[k+1]-conv(k, lambda i,j: d[i]*u[j]*item(i,j,4,0)
                          + c[i]*y[j]*item(i,j,0,4)) for k in range(n-s)]
        c, d = cd, dd
    return result


def direct(n):
    # L_m/4^(m-1) via the original operator P, without a Lie polynomial.
    w, v = [0, 1], [0, 1]
    for i in range(2, n+1):
        w.append(sum((1-2*j)*v[j]*w[i-j] for j in range(1, i)))
        v.append(sum(j*w[j]*w[i+1-j] for j in range(1, i+1)))
    def act(a):
        return [sum(j*a[j]*w[i+1-j] for j in range(1, i+1)) for i in range(n+1)]
    b = act(act(v))
    ww = [sum(w[j]*w[i-j] for j in range(1, i)) for i in range(n+2)]
    k = [0] + [sum(ww[j]*w[i+2-j] for j in range(2, i+2)) for i in range(1, n+1)]
    out = [0]
    for m in range(1, n+1):
        out.append(b[m])
        b = [0]*m + [(i-m)*b[i] + 2*(i+1)*sum(j*j*k[i-j]*b[j] for j in range(m, i))
                    for i in range(m, n+1)]
    return out


def ghosts(m, n=196):
    M = 49
    w, v = [0, 1], [0, 1]
    for i in range(2, n+1):
        w.append(sum((1-2*j)*v[j]*w[i-j] for j in range(1, i)) % M)
        v.append(sum(j*w[j]*w[i+1-j] for j in range(1, i+1)) % M)
    ww = [sum(w[j]*w[i-j] for j in range(1, i)) % M for i in range(n+2)]
    k = [0]+[sum(ww[j]*w[i+2-j] for j in range(2, i+2)) % M for i in range(1,n+1)]
    f = 2*m*m*(m+1)
    g, u, d = [1], [0], [0]
    for i in range(1, n+1):
        u.append(sum(k[j]*g[i-j] for j in range(1, i+1)) % M)
        d.append((i*u[i]+f*sum(u[j]*u[i-j] for j in range(1, i))) % M)
        dd = i*d[i]+f*sum(u[j]*d[i-j] for j in range(1, i))
        g.append(-2*((3*m*m+2*m)*u[i]-(3*m+1)*d[i]+dd) % M)
    return [f*x % M for x in u]


def red(t, m):
    return int(t.numerator)*pow(int(t.denominator), -1, m) % m


def main():
    E = exceptional()
    K = companion(E)
    assert jet(E) == -3440 and jet(K) == 9632
    assert [jet(E, s+1) % 7 for s in range(7)] == [2, 2, 2, 4, 6, 0, 2]
    assert [jet(K, s+1) % 7 for s in range(7)] == [0, 0, 1, 0, 6, 3, 0]
    C = companion_data(23)
    assert [k % 7 for k,d in C[1:15]] == [5,6,6,3,3,1,0,0,2,2,4,1,0,0]
    assert [C[s][1] % 7 for s in [7,8,13]] == [1,6,5]
    B = direct(78)
    assert all((s+1)*C[s][0] == -4*s*B[s]*2**(s-1) for s in range(1,24))
    assert [B[s]*2**(s-1) % 7 for s in range(1,15)] == [1,3,5,3,4,0,3,0,1,4,4,6,0,0]
    for m in range(5, 24):
        s = m-4
        k,d = C[s]
        kh = 5*jet(K)*d - (s+1)*k*jet(K, s+1)
        c = Q(-C[m][0], kh)
        if m <= 7:
            assert c == [Q(-1284,10871),Q(3963,2251),Q(-15958329,25209838)][m-5]
        if m % 7 in [3,4,5] and m >= 8:
            assert red(7*c,7) == {3:2,4:4,5:6}[m%7]
        if m % 7 == 2:
            assert red(c,7) == 6
    print("H seed and differentiated seven-step data OK")
    def t(m):
        return Q(B[m], (m+1)*factorial(m-1))
    for rs, expected in [(range(1,49,7),[25,19,36,25,28,30,41]),
                         (range(6,48,7),[32,7,43,2,3,20])]:
        assert [red(t(r),49) for r in rs] == expected
        print("r =",list(rs),"T_r mod 49 =",expected)
        for r in rs:
            g = ghosts(r)
            assert all((g[7*d]-g[d]) % 7 == 0 for d in range(1,29) if d%7)
            assert all((g[49*d]-g[7*d]) % 7 == 0 for d in (2,3))
            h = (g[49]-g[7]) % 49
            assert h == (42 if r%7 == 1 else 2*(r+1) % 49)
            if r in [29,13]:
                assert red(7*t(r+49),49) * pow(h//7,-1,49) % 49 == (7 if r == 29 else 14)
    print("Artin-Hasse coefficients and first differences OK")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
