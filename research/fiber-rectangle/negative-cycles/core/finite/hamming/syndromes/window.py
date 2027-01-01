"""Compute (c_m / 2**g) mod 2**q without a bound on h or pole exclusions.

See sharp.md for the cutoff and window.md for precision. Python >=3.10.
The unit-factorial table uses memory exponential in q. For short examples
the ordinary integer binomial coefficient is used instead.
"""
from math import comb
from functools import lru_cache
from check_decoder import coeff, val
from laurent import expand
from verify import dual, residue, syndrome, decode


@lru_cache(maxsize=2)
def odd_table(bits):
    mod = 1 << bits
    a = [1] * mod
    for i in range(1, mod):
        a[i] = a[i-1] * (i if i & 1 else 1) % mod
    return a


def odd_part_factorial(n, bits):
    mod = 1 << bits
    a = odd_table(bits)
    u = 1
    while n:
        b, r = divmod(n, mod)
        u = u * pow(a[-1], b, mod) * a[r] % mod
        n >>= 1
    return u


def binomial(n, r, q):
    """Return an exact valuation and the odd part modulo 2**q, or None for 0."""
    sign = 1
    if n < 0:
        n, sign = r - 1 - n, (-1)**(r & 1)
    if n < r:
        return None
    v = r.bit_count() + (n-r).bit_count() - n.bit_count()
    if r < 500 or r <= q:
        return v, sign * (comb(n, r) >> v) % (1 << q)
    mod = 1 << q
    d = odd_part_factorial(r, q) * odd_part_factorial(n-r, q)
    return v, sign * odd_part_factorial(n, q) * pow(d, -1, mod) % mod


def window(m, q):
    assert m >= 1 and q >= 1
    r = m-1
    ell = m.bit_length()
    lam, p, M = coeff(m, 2*ell + q)
    T = (m - lam) % (1 << p)
    g = (r & T).bit_count()
    cutoff = 4*q + 16
    target = q + g
    assert p >= ell + target
    total = 0
    for i, a in M.items():
        if i <= -4*q-8 or i >= cutoff or val(a) >= target:
            continue
        b = binomial(r+T-i, r, q + cutoff.bit_length())
        if b is None:
            continue
        e, u = b
        if val(a) + e >= target:
            continue
        assert val(a) + e >= g - cutoff.bit_length()
        total = (total + (a*u << e)) % (1 << target)
    assert total % (1 << g) == 0
    return g, total >> g


def coded_depth(u, data, j=0):
    """One 16-bit extension per 7-bit group, choosing lexicographically first
    legal blocks in increasing integer order, least significant group first.
    The optional j selects another extension.
    """
    assert u in (9, 41, 89)
    m, e = u, 24
    for group in data:
        assert 0 <= group < 128
        m += group << e
        e += 7
        for b in (5, 4):
            R = expand(e+b, m)[0].get(0, 0)
            v = (m - 2*m*m*(m+1)*R) >> e
            # Compute the derivative by a finite difference mod 2^(2b).
            def T(x):
                return x - 2*x*x*(x+1)*expand(2*b, x)[0].get(0, 0)
            slope = ((T(m+(1<<b))-T(m)) >> b) % (1 << b)
            assert slope % 16 == 9
            legal = []
            for x in range(1<<b):
                y = (v + slope*x) % (1<<b)
                if b == 5:
                    ok = any(((x & y) >> k & 1) and ((x ^ y) >> (k+1) & 1)
                             for k in range(4))
                else:
                    ok = x < 8 and y < 8
                if ok:
                    legal.append(x)
            assert len(legal) >= (8 if b == 5 else 3)
            j, c = divmod(j, len(legal))
            m += legal[c] << e
            e += b
    assert not j
    return m, e


def check():
    # Direct integer addition of the position checks vs. the shifted sum.
    for m, _, terms in dual(89):
        if m not in (1, 2, 3, 4, 7, 9, 13, 16, 29, 41, 49, 89):
            continue
        q = 6
        g, digit = window(m, q)
        assert g == min(val(a.numerator) for a in terms if a)
        assert digit << g == residue(sum(terms), g+q)
        row = [residue(a, g+q) for a in terms]
        total = sum(t & 1 for t in row)
        for k in range(1, g+q):
            X = {i for i,t in enumerate(row) if t >> k & 1}
            Y = decode(m, k, syndrome(X, m.bit_length(), k))
            assert Y == X
            total += len(Y) << k
        assert total % (1 << (g+q)) == digit << g
    print("Position checks, rational sum and normalized window agree")
    for u, delta in ((9,-6), (41,1), (89,0)):
        for word in (7, 127):
            # Both are codewords of the [7,4,3] Hamming code.
            m, e = coded_depth(u, [word])
            assert m >> 24 & 127 == word
            R = expand(e, m)[0].get(0, 0)
            T = (m-2*m*m*(m+1)*R) % (1<<e)
            r = m-1
            assert r+T < 1<<e
            h = T.bit_count()+r.bit_count()-(r+T).bit_count()
            g = (r & T).bit_count()
            pred = h + delta
            assert pred > g
            assert window(m, 1+pred-g) == (g, 1 << (pred-g))
            print("u word m g h v(c):", u, word, m, g, h, pred)
    print("Systematic Hamming extensions PASS")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
