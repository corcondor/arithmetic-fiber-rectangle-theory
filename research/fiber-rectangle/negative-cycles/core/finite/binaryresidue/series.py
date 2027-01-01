"""Independent Laurent calculations for the original single bracket.

All y-polynomials are dictionaries (integer power -> coefficient mod 2^P).
No cutoff on either end is imposed inside the Laurent arithmetic.
Only the standard library is required. Run with assertions enabled.
"""
from functools import lru_cache
from math import comb


def val(n):
    return (n & -n).bit_length() - 1 if n else 10**9


def binom(x, k):
    return (-1)**k * comb(k-1-x, k) if x < 0 else comb(x, k)


def inverse(n, mask=-1):
    """a, v, T/v, T via the equations in inverse.md and left.md."""
    a, v, p, vp, h, e, t, tp = ([] for _ in range(8))
    def prod(r, s, j):
        return sum(r[i] * s[j-i] for i in range(j+1)) & mask
    for j in range(n+1):
        v.append(prod(p, v, j-1) if j else 1)
        vp.append((j+1)*v[j] & mask)
        h.append(prod(v, vp, j))
        a.append((v[j]-2*h[j]+2*prod(a, h, j-1)) & mask)
        p.append((j+2)*a[j] & mask)
        e.append(((j+1)*h[j]-2*(j+2)*prod(v, tp, j-1)) & mask)
        t.append(prod(v, e, j))
        tp.append((j+1)*t[j] & mask)
    return a, v, e, t


class Ring:
    def __init__(self, prec):
        self.prec = prec
        self.mod = 1 << prec
        self.mask = self.mod - 1

    def clean(self, d):
        return {j: x & self.mask for j, x in d.items() if x & self.mask}

    def add(self, *pairs):
        d = {}
        for x, p in pairs:
            for j, a in p.items():
                d[j] = d.get(j, 0) + x*a
        return self.clean(d)

    def shift(self, p, h):
        return {j+h: x for j, x in p.items()}

    def mul(self, *ps):
        p = ps[0]
        for q in ps[1:]:
            if len(p)*len(q) > 640 and (max(p)-min(p)+max(q)-min(q) < 4*(len(p)+len(q))):
                # Kronecker substitution with enough room that adjacent
                # coefficient products do not overlap, even before reduction.
                width = (2*self.prec+min(len(p), len(q)).bit_length()+7)//8
                def packed(x):
                    lo, hi = min(x), max(x)
                    return int.from_bytes(b''.join((x.get(h, 0)&self.mask).to_bytes(
                        width, 'little') for h in range(lo, hi+1)), 'little')
                first, last = min(p)+min(q), max(p)+max(q)
                raw = (packed(p)*packed(q)).to_bytes(width*(last-first+1), 'little')
                p = self.clean({first+j: int.from_bytes(raw[i:i+width], 'little')
                                for j, i in enumerate(range(0, len(raw), width))})
                continue
            z = {}
            for j, x in p.items():
                for k, y in q.items():
                    z[j+k] = z.get(j+k, 0) + x*y
            p = self.clean(z)
        return p

    def power(self, p, n):
        assert n >= 0
        x = {0: 1}
        while n:
            if n % 2:
                x = self.mul(x, p)
            n //= 2
            if n:
                p = self.mul(p, p)
        return x

    def exp_small(self, p):
        # exp(p) for p divisible by 4. At the h-th step p/4 is
        # multiplied h times, with precision loss at most two
        # before restoring 4^h and removing the 2-part of h!.
        assert all(x % 4 == 0 for x in p.values())
        if not p:
            return {0: 1}
        p = {j: x//4 for j, x in p.items()}
        result = term = {0: 1}
        weight = 0
        odd = 1
        for h in range(1, self.prec):
            k = val(h)
            weight += 2-k
            odd = odd*(h >> k) & self.mask
            term = self.mul(term, p)
            if weight < self.prec:
                factor = pow(odd, -1, self.mod) << weight
                result = self.add((1, result), (factor, term))
        return result

    def exp_zero_at_one(self, p):
        assert not (sum(p.values()) & self.mask)
        if all(x % 4 == 0 for x in p.values()):
            return self.exp_small(p)
        assert {j for j, x in p.items() if x % 4} == {-2, -4}
        c = p[-2]
        # Remove H(c*y^-2)-H(c), with H(X)=sum X^(2^r)/2^r.
        h, r = {}, 1
        while r - val(r) < self.prec:
            h[-2*r] = c**r//r & self.mask
            r *= 2
        h[0] = -sum(h.values())
        # Integer-lifted recurrence for the coefficients of E=exp(H).
        # h*e[h]=sum e[h-2^r]. Extra digits pay for the divisions.
        coeff = [1]
        large = 1 << (2*self.prec)
        for n in range(1, self.prec):
            u = sum(coeff[n-(1 << j)] for j in range(n.bit_length()))
            b = val(n)
            assert u % (1 << b) == 0
            coeff.append((u >> b) * pow(n >> b, -1, large) % large)
        e = {-2*j: a*c**j & self.mask for j, a in enumerate(coeff)}
        e = self.add((pow(sum(e.values()), -1, self.mod), e))
        return self.mul(e, self.exp_small(self.add((1, p), (-1, h))))


@lru_cache(maxsize=12)
def static(prec):
    """Compose u=u(zeta) by formal inversion, then zeta=1-y."""
    w = Ring(prec)
    n = (4*prec+2)//3 + 2
    a, v, e, t = inverse(n, w.mask)
    z1 = [(j+1)*x & w.mask for j, x in enumerate(a)]
    def poly(x, y):
        z = [0]*(n+1)
        for j, l in enumerate(x):
            if l:
                for k, r in enumerate(y[:n+1-j]):
                    z[j+k] += l*r
        return [l & w.mask for l in z]
    def recip(x):
        z = [pow(x[0], -1, w.mod)]
        for j in range(1, n+1):
            z.append(-z[0]*sum(x[i]*z[j-i] for i in range(1, j+1)) & w.mask)
        return z
    ua = [0, 1] + [0]*(n-1)
    aa = recip(a)
    # [zeta^i] r(u) = [u^i] r(u)*zeta'(u)/a(u)^(i+1)
    # No division by i. This also computes the inverse function.
    rr = [poly(z1, b) for b in (ua, a, poly(ua, poly(z1, v)))]
    rr.extend([recip(v), e])
    out = [[] for _ in rr]
    ap = aa
    for j in range(n+1):
        for h, r in zip(out, rr):
            h.append(sum(ap[j-l]*r[l] for l in range(j+1)) & w.mask)
        ap = poly(aa, ap)
    def to_y(r):
        return w.clean({k: (-1)**k*sum(comb(j, k)*r[j] for j in range(k, n+1))
                        for k in range(n+1)})
    for index, r in enumerate(out):
        assert all(4*val(x) >= 3*(j-(index in (0, 2))) for j, x in enumerate(r))
    u, a, dz, inv, seed = (to_y(r) for r in out)
    assert w.mul(u, a) == {0: 1, 1: w.mask}
    return w, w.shift(u, -2), a, dz, inv, seed


def moving(m, prec):
    """Return G, U and H independently in the new coordinate."""
    w, K, a, dz, inv, seed = static(prec)
    one = {0: 1}
    f = 2*m*m*(m+1) & w.mask
    def d(g):
        return w.mul(dz, {j: -j*x for j, x in g.items()})
    g = one
    for _ in range(prec+1):
        u = w.mul(K, g)
        du = w.add((1, d(u)), (f, w.mul(u, u)))
        ddu = w.add((1, d(du)), (f, w.mul(u, du)))
        nxt = w.add((1, one), (-2*(3*m*m+2*m), u),
                    (2*(3*m+1), du), (-2, ddu))
        if nxt == g:
            break
        g = nxt
    else:
        raise AssertionError("iteration did not stabilize")
    h = w.shift(w.mul({0: -1}, inv, g), -2)
    for j, x in h.items():
        assert 4*val(x) >= max(3*j+6, -2*j-4)
    return g, u, h


def expansion(m, bits=21):
    """Return Lambda with guard digits and Laurent coefficients t_j at bits digits."""
    prec = bits + bits.bit_length() + 4
    g, u, h = moving(m, prec)
    w, K, a, dz, inv, seed = static(prec)
    r = Ring(bits)
    f = 2*m*m*(m+1)
    lam = f*h[0] & w.mask
    assert val(h[0]) == 2
    jlog = {}
    for j, x in h.items():
        if j:
            b = val(j)
            assert prec-b >= bits and val(x*f) >= b
            jlog[j] = (x*f >> b)*pow(j >> b, -1, r.mod) & r.mask
    jlog[0] = -sum(jlog.values()) & r.mask
    e = r.exp_zero_at_one(jlog)
    t = r.mul(r.power(r.clean(a), m & r.mask), r.clean(seed),
              r.add((1, {0: 1}), (-2*m*(m+1), u)), e)
    assert Ring(1).clean(t) == {0: 1}
    d = min(val(f), bits+10)
    for j, x in t.items():
        if j > 0:
            assert (4*val(x)-3*j)*(1 << d) >= -j
        elif j < -2:
            assert 8*val(x) >= 8-j
    return lam, t


def residue(t, i, sign, m):
    return sum(x*binom(m+sign*j-i-1, sign*j-i)
               for j, x in t.items() if sign*j >= i)
