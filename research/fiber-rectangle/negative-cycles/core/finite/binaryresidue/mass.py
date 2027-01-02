"""Certified bounds for binary valuation-error densities. See law.md."""
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction
from math import comb
from series import expansion, residue, val
from digits import jets
from checks import first, lift

def two(p):
    return Fraction(1, 1 << p)

def lower(q, a, d, n):
    i = 2*q*(2*n+1)+2*d
    # At least nu(i)+ceil(11*i/16) digits before division.
    return val(i)+(11*i+15)//16-a-2

def threshold(q, a, d):
    return 3*q//2 + (a+1 if d == 0 else 2+2*(q == 4)-(q == 2))

def entry(q, a, d, n, jets_r, precision):
    i = 2*q*(2*n+1)+2*d
    k = lift(d, q, 2*n+1, precision+1, jets_r)
    m = q*k+d
    assert val(first(k, q, d, jets_r)-(2*n+1)) >= precision+1
    assert m > i
    bits = precision+a+2
    _, t = expansion(m, bits)
    r = residue(t, i, 1, m)
    v = val(r)+val(i*comb(m-1, i))-a-2
    assert v >= lower(q, a, d, n)
    if not n:
        assert v == threshold(q, a, d)-1
    return min(v, precision)

def enclosure(v):
    with localcontext() as ctx:
        ctx.prec = 240
        d = [Decimal(x.numerator)/x.denominator for x in v]
        return tuple(str(x.quantize(Decimal("1e-22"), rounding=r))
                     for x, r in zip(d, (ROUND_FLOOR, ROUND_CEILING)))

def run(prec=78):
    r = jets()
    both = []
    for delta in (0, -1):
        lo = err = Fraction()
        print("delta", delta, "Q  valuations starting at n=0 (cap", str(prec)+")")
        for a in range(1, 6):
            q = 1 << a
            arr = [threshold(q, a, delta)-1]
            if a <= 3:
                assert entry(q, a, delta, 0, r, prec) == arr[0]
            n = 1
            while lower(q, a, delta, n) < prec:
                arr.append(entry(q, a, delta, n, r, prec))
                n += 1
            print(" ", q, *arr)
            assert all(v >= 5*j for j, v in enumerate(arr))
            if a == 1 and delta == -1:
                assert arr[0] == 3 and arr[8] == 54
            lo += two(a)*sum(two(v) for v in arr if v < prec)
            err += two(a)*(arr.count(prec)*two(prec)+two(lower(q, a, delta, n)-1))
        # For a>=6 the first v is at least 97. The remaining v exceed
        # 97+5*n. The sum of weights of these charts is 1/32.
        err += two(5)*two(96)
        print("  conditional C", lo, "+ [0,", err, "]", *enclosure((lo,lo+err)))
        both.append((lo,err))
    C, err = (sum(x)/2 for x in zip(*both))
    assert err < two(73)
    print("combined C", C, "+ [0,", err, "]", *enclosure((C, C+err)))
    # Only 0 and 8 in the Q=2 odd chart overlap below index 16.
    loss = 3*two(57)
    e0, e1 = two(86), two(87)
    for key, bounds in [
        ("E != 0", (C-loss-e0, C+err-loss+e0)),
        ("E = 0", (1-C-err+loss-e0, 1-C+loss+e0)),
        ("E < 0", (C/2-e1,(C+err)/2)),
        ("E > 0", (C/2-loss-e0,C/2+err/2-loss+e0+e1)),
        ("P(-) minus P(+)", (loss-e0-2*e1,loss+e0+2*e1)),
    ]:
        print(key, *enclosure(bounds))

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    run()
