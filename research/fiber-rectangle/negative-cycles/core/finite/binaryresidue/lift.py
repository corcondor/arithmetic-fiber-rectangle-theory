"""Construct and check prescribed valuation differences using lifting.md."""
from math import comb
from digits import jets
from series import val, expansion, residue
from checks import Lambda, first, lift


def binomial_v(b, m, prec):
    """Legendre count for the moving binomial, with b known mod 2^prec."""
    n, v = m-1, 0
    assert 0 < n < 1 << prec
    for d in range(1, prec+1):
        q = 1 << d
        r = b % q
        v += int(1 <= r <= n % q)
    assert r > n
    return v


def pieces(a, delta, k, jets_r, h):
    """Compute R_*, A_* at one tie to h digits, no m-sized iteration."""
    q = 1 << a
    m = q*k+delta
    T = 3*q//2 + (a+1 if delta == 0 else 2)
    i0 = 2*q + 2*delta
    assert a >= 4
    assert val(first(k, q, delta, jets_r)-1) == T
    max_i = 5*(h+a+2)
    assert max_i < i0+2*q*2**T
    # For i>max_i the lower terms have valuation at least
    # (1/4-1/(2q))*i-a-1 >= h. For i0<i<M use also
    # (1/2-1/(2q))*i-log2(i) >= h; ensure max_i>=i0.
    assert max_i >= i0
    assert (max_i+1)*(q-2) >= 4*q*(h+a+1)
    assert (max_i+1)*(q-1) >= 2*q*(h+(max_i+1).bit_length())
    assert m > max_i
    lam = Lambda(m, jets_r) % 2**84
    s, b = m-lam, 2*m-lam
    bits = h+a+T+2
    assert 2*(a+T+1)+h <= 84
    l, t = expansion(m, bits)
    assert val(l-lam) >= bits
    mask = (1 << h)-1
    reg = sum(t.values())
    for i in range(1, max_i+1):
        p = (-1)**i * i*comb(m-1, i)
        for sign, den in [(-1, s+i), (1, b-i)]:
            if i == i0 and sign == 1:
                continue
            d = val(den)
            assert d <= a+1+T and bits >= d+h and 84 >= 2*d+h
            num = sign*p*residue(t, i, sign, m)
            assert val(num) > d
            reg += (num >> d)*pow(den >> d, -1, mask+1)
    lead = i0*comb(m-1, i0)*residue(t, i0, 1, m)
    assert val(lead) == T+a+1 and reg % 2
    return reg & mask, (lead >> (T+a+1)) & mask


def examples(delta, r):
    a, q = 4, 16
    T = 3*q//2 + (a+1 if delta == 0 else 2)
    # All differences of R_* have valuation >= T-a-2.
    # For A_* use the Gauss bound eta*i0-a-2 of lifting.md.
    i0 = 2*q+2*delta
    bits = 8
    assert T-a-2 >= bits and i0*(q-1) >= 2*q*(bits+a+2)
    k0 = lift(delta, q, 1+2**T, T+1, r)
    R, A = pieces(a, delta, k0, r, bits)
    print("Q", q, "delta", delta, "T", T, "R A mod 256", R, A)
    print("  h, k, m, v(B_m), v(S_m), v(L_m)")
    for h in [-12, -3, -1, 1, 2, 3, 4, 5, 6, 7]:
        if h > 0:
            x = ((2**h-A)*pow(R, -1, 2**(h+1))) % 2**(h+1)
            ell = T+h+2
            target = 1+(x << T)+2**(ell-1)
        else:
            ell = T-h+1
            target = 1+2**(ell-1)
        k = lift(delta, q, target, ell, r)
        m = q*k+delta
        F = first(k, q, delta, r)
        assert F % 2**ell == target >= 2**(ell-1)
        assert 3 <= k < 2**ell
        if h > 0:
            assert val(F-1) == T
            assert val(((F-1) >> T)*R+A) == h
            assert pieces(a, delta, k, r, h+1) == (R % 2**(h+1), A % 2**(h+1))
        else:
            assert val(F-1) == T-h
        vb = binomial_v(2*q*F+2*delta, m, a+1+ell)
        vs = vb+h
        vl = vs+3*(m-1)-(m-1).bit_count()
        assert vs >= 0
        print(" ", h, k, m, vb, vs, vl)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    r = jets()
    for d in (0, -1):
        examples(d, r)
