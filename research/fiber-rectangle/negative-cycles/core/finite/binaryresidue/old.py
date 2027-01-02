"""Check the first overlap in the older coordinate x=z(1-z).

The only shared algebra operations are addition and multiplication of
Laurent polynomials modulo a power of two. W and C are calculated in x.
The exceptional exponential is evaluated by a different recurrence.
"""
from math import comb
from series import Ring, val
from digits import jets
from checks import lift


def static_x(n, mask):
    # V=WW', then W=x+W(V-2DV), directly in x.
    w, v = [0, 1], [0, 1]
    for j in range(2, n+1):
        w.append(sum(w[j-r]*(1-2*r)*v[r] for r in range(1, j)) & mask)
        v.append(sum(w[j-r+1]*r*w[r] for r in range(1, j+1)) & mask)
    def step(p):
        return [0]+[sum(w[j+1-r]*r*p[r] for r in range(1, j+1)) & mask
                    for j in range(1, n+1)]
    b = step(step(v))
    # (W^3)'=3WV. Compute W^3 by ordinary multiplication.
    sq = [sum(w[r]*w[j-r] for r in range(1, j)) & mask
          for j in range(n+2)]
    w3 = [sum(w[r]*sq[j-r] for r in range(1, j-1)) & mask
          for j in range(n+3)]
    c = [0]
    for j in range(1, n+1):
        c.append((b[j]-2*(j+1)*sum(r*c[r]*w3[j-r+2] for r in range(1, j))) & mask)
    def at_z(p):
        return [sum((-1)**(j-r)*comb(r, j-r)*p[r]
                    for r in range((j+1)//2, j+1)) & mask for j in range(n+1)]
    def at_y(p):
        return {j: a for j in range(n+1)
                if (a := ((-1)**j*sum(comb(r, j)*p[r] for r in range(j, len(p))) & mask))}
    W, C = at_z(w), at_z(c)
    A = [C[j]-2*C[j-1] for j in range(1, n+1)]
    assert all(5*val(t) >= j for p in (W[1:], A) for j, t in enumerate(p))
    return at_y(W[1:]), at_y(A)


def old_log(m, P):
    w = Ring(P)
    W, A = static_x(5*P+1, w.mask)
    z = {0: 1, 1: w.mask}
    w3 = w.mul(W, W, W)
    K = w.shift(w.mul(z, w3), -2)
    # D=y(1-y)/(1-2y) d/dy
    d = w.mul(z, {j: 1 << j for j in range(P)})
    def D(p):
        return w.mul(d, {j: j*x for j, x in p.items()})
    f = 2*m*m*(m+1)
    g = {0: 1}
    for _ in range(P+1):
        u = w.mul(K, g)
        du, u2 = D(u), w.mul(u, u)
        g2 = w.add((1, {0: 1}), (-2*(3*m*m+2*m), u),
                   (2*(3*m+1), du), (2*(3*m+1)*f, u2), (-2, D(du)),
                   (-6*f, w.mul(u, du)), (-2*f*f, w.mul(u, u2)))
        if g == g2:
            break
        g = g2
    else:
        raise AssertionError('iteration did not stabilize')
    h = w.shift(w.mul({0: 1, 1: -2}, w3, g), -2)
    return A, u, h


def exponential(p, r):
    assert r.prec >= 4 and {j for j, x in p.items() if x % 4} == {-2, -4}
    # Put s=y^-2, remove the power series exp(2s-2s^2) at s=0.
    # Normalize by its actual value at s=1, which is -1.
    # n*a_n=2*a_(n-1)-4*a_(n-2). Keep a factorial's worth of guards.
    a = [1, 2]
    bound = 4*r.prec
    huge = 2**(r.prec+bound)
    for j in range(2, bound):
        h = val(j)
        b = 2*a[-1]-4*a[-2]
        assert val(b) >= h
        a.append(((b >> h)*pow(j >> h, -1, huge)) % huge)
    assert all(4*val(b) >= j for j, b in enumerate(a))
    s = r.clean({-2*j: x for j, x in enumerate(a)})
    assert sum(s.values()) & r.mask == r.mask
    s = r.add((-1, s))
    p = r.add((1, p), (1, {-2: -2, -4: 2}))
    assert all(x % 4 == 0 for x in p.values())
    # Horner expansion of exp(p), with extra digits for divisions.
    w = Ring(r.prec*2)
    q, weight = {0: 1}, 1
    for j in range(r.prec, 0, -1):
        weight *= j
        q = w.add((1, {0: weight}), (1, w.mul(p, q)))
    v = val(weight)
    assert all(val(x) >= v for x in q.values())
    inv = pow(weight >> v, -1, r.mod)
    return r.mul(s, r.clean({i: (x >> v)*inv for i, x in q.items()}))


def check(n, precis, data):
    # Q=2, delta=-1, i=8n+2, w=(F(k)-1)/2.
    k = lift(-1, 2, 2*n+1, precis+1, data)
    m, i = 2*k-1, 8*n+2
    assert m > i
    r = Ring(precis+3)
    P = r.prec+r.prec.bit_length()+5
    A, u, h = old_log(m, P)
    f = 2*m*m*(m+1)
    assert val(2*m-i-f*h[0]) >= precis+3
    t = {}
    for l, a in h.items():
        if l:
            b = val(l)
            assert val(a*f) >= b and P-b >= r.prec
            t[l] = ((a*f >> b)*pow(l >> b, -1, r.mod)) & r.mask
    t[0] = -sum(t.values()) & r.mask
    e = exponential(t, r)
    G = r.mul(r.clean(A), r.add((1, {0: 1}), (-2*m*(m+1), u)), e)
    B = sum(x*comb(m+j-i-1, j-i) for j, x in G.items() if j >= i) & r.mask
    p = i*comb(m-1, i)
    c = (B*p >> 3) % 2**precis
    print("center", n, "index", i, "precision", precis, "k", k)
    print("  old variable valuations B, p, c", val(B), val(p), val(c))
    print("  c mod 2^precision", c)
    return c, m, i


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    from series import expansion, residue
    data = jets()
    for n, prec, target in [(0, 12, 3), (1, 14, 8), (8, 60, 54)]:
        c, m, i = check(n, prec, data)
        _, t = expansion(m, prec+3)
        p = i*comb(m-1, i)
        other = (p*residue(t, i, 1, m) >> 3) % 2**prec
        assert val(c) == target and other == c
        print("  all", prec, "digits agree with the inverse coordinate")
