"""Reproducible checks of the residue pencil, reflection and second obstruction.
Python 3.8+, standard library only. No search or large tables.
"""
from math import prod


def mul(a, b, n, p):
    return [sum(a[i] * b[k-i] for i in range(max(0, k+1-len(b)),
                                               min(k+1, len(a)))) % p
            for k in range(n+1)]


def data(p):
    n = 3*p+4
    w, v = [0, 1], [0, 1]
    for k in range(2, n+1):
        w.append(sum((1-2*i)*v[i]*w[k-i] for i in range(1, k)) % p)
        v.append(sum(i*w[i]*w[k+1-i] for i in range(1, k+1)) % p)
    sq = mul(w, w, n, p)
    k = mul(sq, w, n, p)[2:]
    j = [1]
    for i in range(1, 3*p+1):
        j.append(-sum(k[h+1]*j[i-h] for h in range(1, i+1)) % p)
    assert j[:3] == [1, 3, -24 % p]
    dv = [i*v[i] for i in range(1, len(v))]
    bv = [z*pow(2, -1, p) % p for z in sq[1:]]
    bb = [(u-z*pow(2, -1, p)) % p
          for u, z in zip(mul(sq, dv, n, p), mul(v, v, n, p))][1:]
    return j, k, bv, bb


def delta(p, r, a, k):
    f = 2*r*(r+1)*(r+a) % p
    u, g, t = [0], [1], [0]
    for i in range(1, 2*p+1):
        y = sum(k[j]*g[i-j] for j in range(1, i+1)) % p
        u.append(y)
        z = (i*y + f*sum(u[j]*u[i-j] for j in range(1, i))) % p
        t.append(z)
        h = (i*z + f*sum(u[j]*t[i-j] for j in range(1, i))) % p
        g.append(-2*((3*r*r+2*(a+1)*r+a)*y-(3*r+a+1)*z+h) % p)
    return (u[p]-int(f != 0)) % p, (u[2*p]-int(f != 0)*u[2]) % p


def d(p, r, i):
    return 2*(r+i)*(r+i+1)*pow(i, -1, p) % p


def solve(p, r, a, j):
    v = [0, 1]
    for i in range(1, p):
        h = d(p, r, i)*(r+i+a)*v[i]
        v.append((-h-sum(j[i+1-t]*v[t] for t in range(1, i+1))) % p)
    return v[:-1], v[-1]


def pair(p, j, v, w):
    vw = mul(v, w, 2*p, p)
    return -sum(vw[i]*j[2*p+1-i] for i in range(2, 2*p-1)) % p


def check_source(p, r, j, k, bb):
    # Compare (6) modulo X^2 with solving the pencil on a normalized column.
    def step(h, b):
        n = 2*p+4
        q = mul(k, [2*i*i*(i+1)*z % p for i, z in enumerate(h)], n, p)
        return [((i-b)*h[i]+z) % p for i, z in enumerate(q)]
    h = bb if r == 1 else step(bb, 1)
    g = step(h, r)
    rhs = mul(g, j, r+2*p, p)
    assert h[r+1] == (-5 if r == 1 else 99) % p

    def kernel(t, a):
        b, e = solve(p, t, a, j)
        # First variation of the solution with entry 1 fixed.
        c = [0, 0]
        for i in range(1, p):
            u = d(p, t, i)*(t+i+a)*c[i]
            u += sum(j[p+1+i-l]*b[l] for l in range(1, p))
            u += sum(j[1+i-l]*c[l] for l in range(1, i+1))
            c.append(-u % p)
        return b, c[:-1], e, c[-1]
    _, _, e, f = kernel(r, 0)
    w, y, _, _ = kernel(-1-r, 1)
    # Both sides multiplied by the same unit, i.e. normalize ell_(p-1)=1.
    a = sum(w[p-i]*rhs[r+i+1] for i in range(1, p))
    b = sum(w[p-i]*rhs[r+i+1+p]+y[p-i]*rhs[r+i+1] for i in range(1, p))
    assert (e*h[r+1] + a) % p == 0
    assert (e*h[r+1+p] + f*h[r+1] + b) % p == 0


def check(p):
    j, k, bv, bb = data(p)
    cases = []
    if p >= 13:
        for r in (1, 2):
            check_source(p, r, j, k, bb)
    for r in range(1, p-1):
        assert prod(d(p, r, t) or 1 for t in range(1, p)) % p == pow(4, -1, p)
        for a in range(p):
            v, e = solve(p, r, a, j)
            w, f = solve(p, -1-r, 1-a, j)
            h, h2 = delta(p, r, a, k)
            assert e == f == h
            if r == 1:
                for b, beta in [(-pow(2, -1, p), bv), (3*pow(2, -1, p), bb)]:
                    z = [i*beta[i+1]*pow(beta[2], -1, p) % p for i in range(p)]
                    assert (e + (a-b)*sum(w[p-i]*d(p, r, i)*z[i]
                                          for i in range(1, p))) % p == 0
                    if (a-b) % p == 0:
                        assert z == v
            if e == 0 and (r+a) % p:
                q = pair(p, j, v, w)
                assert h2 == q
                if a == 0 and r in (1, 2, 5):
                    cases.append((r, h2))
    print('p =', p, 'all r, alpha OK. For alpha = 0, r in {1,2,5}, delta1 = 0 -> (r,delta2):', cases)


if __name__ == '__main__':
    for p in [7, 11, 13, 17, 19]:
        check(p)
