"""A compiled digit formula. No table indexed by depth. See packet.md."""
from functools import lru_cache
from math import comb, factorial
from series import val, expansion, residue, binom
from checks import raw, Lambda
from digits import jets


@lru_cache(None)
def jet_data():
    return jets()


def lam(m, bits):
    if bits <= 84:
        return Lambda(m, jet_data()) % (1 << bits)
    return expansion(m, bits)[0] % (1 << bits)


def params(q):
    assert q > 0
    d = 6
    while 11*(1 << d) < 16*(q+d+1):
        d += 1
    return d, 1 << d, q+d


def sample(c, q, j):
    """Return 2^d times regular part and the single unscaled numerator."""
    d, M, P = params(q)
    h = (32*P+2)//3
    # A polynomial interpolant will be used only on the unit ball,
    # including at arguments that are not positive integers.
    m = c+M*(j+1)
    bits = d+P
    # The possible shift is invisible modulo 2^P on the sample disk.
    assert (1 << bits) > h
    if 1 <= (lam(m, bits+1)-m) % (2 << bits) <= h:
        m += (1 << bits)
    L = lam(m, q+2*bits)
    s, b = m-L, 2*m-L
    i0 = b % M
    assert i0 % 2 == 0
    D = max([d] + [val(s+i) for i in range(1, h+1)])
    assert D <= bits
    # Nonresonant upper terms lose at most d-1 digits.
    tbits = q+D
    ell, t = expansion(m, tbits)
    assert val(ell-L) >= tbits
    mask = (1 << P)-1
    reg = M*((-1)**(m+1))
    assert val(sum(t.values())-(-1)**(m+1)) >= tbits
    for sign, limit in ((-1, h), (1, M-1)):
        for i in range(1, min(limit, m-1)+1):
            if sign == 1 and i == i0:
                continue
            den = s+i if sign == -1 else b-i
            v = val(den)
            assert v <= D
            x = residue(t, i, sign, m)
            if sign < 0:
                assert val(x) >= v
            n = sign * (-1)**i * i * comb(m-1, i) * M * x
            assert val(n) >= v
            reg += (n >> v) * pow(den >> v, -1, mask+1)
    spec = residue(t, i0, 1, m) if i0 else 0
    return i0, reg & mask, spec & mask


def differences(ys, bits):
    out = []
    while ys:
        out.append(ys[0] % (1 << bits))
        ys = [b-a for a,b in zip(ys, ys[1:])]
    assert all(val(x) >= j for j,x in enumerate(out))
    return tuple(out)


@lru_cache(None)
def compile_row(c, q):
    d, M, P = params(q)
    assert 0 <= c < M
    idx, u, w = zip(*(sample(c, q, j) for j in range(P)))
    assert len(set(idx)) == 1
    return idx[0], differences(u, P), differences(w, P)


def evaluate_newton(a, z, P):
    # Generalized binomials depend on as few as P+floor(log2 j) bits.
    x = z % (1 << (P+len(a).bit_length()))
    return sum(b*comb(x, i) for i,b in enumerate(a)) % (1 << P)


@lru_cache(None)
def odds(P):
    # d_j = Delta^j ((2n-1)!!)(0). Exact integers, then reduction.
    d = [1, 0]
    for j in range(1, 2*P):
        d.append(2*j*(d[-1]+d[-2]))
    assert all(val(x) >= (j+1)//2 for j,x in enumerate(d))
    return tuple(x % (1 << P) for x in d[:2*P])


def factorial_unit(n, P):
    x = 1
    a = odds(P)
    while n:
        x = x*evaluate_newton(a, (n+1)//2, P) % (1 << P)
        n >>= 1
    return x


def big_binomial(n, r, P):
    assert 0 <= r <= n
    v = r.bit_count()+(n-r).bit_count()-n.bit_count()
    w = factorial_unit(r, P)*factorial_unit(n-r, P)
    return v, factorial_unit(n, P)*pow(w, -1, 1 << P) % (1 << P)


def scaled(r, b, i, P):
    """Valuation and P significant bits each for B and the cleared factor."""
    N = b-1
    if not 1 <= i <= r:
        e, t = big_binomial(N, r, P)
        return e, t, 0, 0
    e, t = big_binomial(N-i, r-i, P)
    u = comb(N, i-1)
    e += val(u)
    t = t*(u >> val(u)) % (1 << P)
    den, top = i*comb(r, i), b-i
    v = e+val(top)-val(den)
    y = t*(top >> val(top))*pow(den >> val(den), -1, 1 << P)
    return v, y % (1 << P), e, t


def apply(m, q):
    """Return g, c_m / 2^g mod 2^q, and selected index."""
    assert m > 0
    d, M, P = params(q)
    i, reg, num = compile_row(m % M, q)
    z = m//M-1
    U = evaluate_newton(reg, z, P)
    W = evaluate_newton(num, z, P)
    r = m-1
    ell = m.bit_length()
    T = m-lam(m, ell)
    g = (r & T).bit_count()
    bits = g+P+ell
    b = (2*m-lam(m, bits)) % (1 << bits)+(1 << bits)
    assert b % M == i
    h, B, e, C = scaled(r, b, i, P)
    assert h >= g and (not C or e >= g-i.bit_count())
    v = (U*B << (h-g))
    if C:
        v += W*C << (e+d-g)
    assert v % M == 0
    return g, (v >> d) % (1 << q), i


def direct(m, q):
    """Uncompiled Laurent calculation. No factorial, pole or Newton formula."""
    r, l = m-1, m.bit_length()
    prec = 2*l+q
    L, t = expansion(m, prec)
    g = (r & (m-L)).bit_count()
    N = (2*m-1-L) % (1 << prec)
    mask = (1 << prec)-1
    # For moderate inputs use Python's exact binomials.
    if N <= max(t)+r:
        N += 1 << prec  # Moving an upper argument costs at most floor(log2 r) bits.
    assert N > max(t)+r
    total = sum(w*(comb(N-j,r) & mask) for j,w in t.items()) & mask
    assert total % (1 << g) == 0
    return g, (total >> g) % (1 << q)


def verify():
    for P in (1, 3, 9, 12, 20):
        for n in list(range(65))+[400, 999, 2048]:
            for r in sorted({0,n//3,n//2,n}):
                v, u = big_binomial(n, r, P)
                x = comb(n, r)
                assert v == val(x) and val(x-(u << v)) >= P+v
    print("unit factorial and Kummer checks OK")
    q = 6
    d, M, P = params(q)
    print("requested bits", q, "residue classes", M, "samples per class", P)
    misses, changed = [], []
    for m, L in enumerate(raw(128), 1):
        g, result, i = apply(m, q)
        f = factorial(m-1)
        v = val(f)
        assert val(L) >= v+g
        want = (L >> (v+g))*pow(f >> v, -1, 1 << q) % (1 << q)
        assert result == want, (m, g, i, result, want)
        if not result:
            misses.append(m)
        if 1 <= i < m:
            changed.append(m)
    print("all integer depths 1..128 match, exceptional index in range", len(changed))
    print("no set bit within the requested window", misses)
    assert misses == [39,84,92,93]
    for m in misses+[2013]:
        g,y,i = apply(m,14)
        if m <= 128:
            f = factorial(m-1)
            L = list(raw(m))[-1]
            assert val(y) == val(L)-val(f)-g < 14
            assert val(L-((f*y) << g)) >= val(f)+g+14
        else:
            assert (g,y) == direct(m,14) and y
        print("extended m,g,digits,index,first absolute bit",m,g,y,i,g+val(y))
    # Inputs outside all interpolation rows.
    for m in (1027,1138,2013,4096,4905):
        g,y,i = apply(m,q)
        assert (g,y) == direct(m,q)
        print("direct Laurent outside sample range", m,g,y,i)
    for m in (2**32+41, 2**44+50, 2**59-3, 2**62+1):
        g,y,i = apply(m,q)
        print("compiled example m,g,digits,index", m,g,y,i)
    print("cached (class, precision) pairs",compile_row.cache_info().currsize)
    # Clear a vanished denominator as a polynomial. No analytic root
    # of the actual family needs to be an ordinary integer here.
    for r in range(2,65):
        for i in range(2,r+1,2):
            cleared = (-1)**(r-i)
            for b in (i,r+1,r+8):
                prod = comb(b-1,i-1)*binom(b-1-i,r-i)
                if b == i:
                    assert prod == cleared
                else:
                    assert (b-i)*prod == i*comb(r,i)*comb(b-1,r)
    print("polynomial identity at and off singular arguments OK")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    verify()
