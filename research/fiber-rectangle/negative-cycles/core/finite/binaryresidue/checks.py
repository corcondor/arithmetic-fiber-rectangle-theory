"""Finite checks of the two one-end theorems. Standard Python 3.10+."""
from math import comb, factorial
from series import val, binom, expansion, residue
from digits import jets


def raw(m):
    """Return L_n/4^(n-1) for n=1,...,m by the integer Lie recurrence."""
    g = [0, 1]
    for n in range(2, m+1):
        v = -n*sum(comb(n-2, i-1)*g[i]*g[n-i]*(i*(n-i)+2*(2*i-n)**2)
                   for i in range(1, n))
        assert v % 2 == 0
        g.append(v//2)
    h = [i**4*g[i] for i in range(1, m+1)]
    for n in range(1, m+1):
        yield h[0]
        h = [h[t+1]+sum(comb(t, i)*(n+i)*(2*(n+t+1)**2-(t-i+1)**2)*h[i]*g[t-i+1]
                        for i in range(t+1)) for t in range(m-n)]


def small_residues():
    for a, v in ((1, 3), (2, 10)):
        q = 1 << a
        values = []
        for k in range(1, 1 << (v+1-a), 2):
            m, i = q*k-1, 2*q-2
            _, t = expansion(m, v+1)
            values.append(residue(t, i, 1, m) % (2 << v))
        assert set(values) == {1 << v}, (q, set(values))
        print("odd first residue Q", q, "classes", len(values), "valuation", v)


def formula(r):
    bits = 21
    mask = (1 << bits)-1
    # Extra digits of Lambda are necessary because binomial evaluation
    # can lose floor(log_2(m-1)) digits.
    indices = range(1, 129)
    bad = []
    for m, l in enumerate(raw(max(indices)), 1):
        if m not in indices:
            continue
        lam, t = expansion(m, bits)
        assert val(lam-Lambda(m, r)) >= bits+(m-1).bit_length()
        n = factorial(m-1)
        assert val(l) >= val(n)
        rhs = ((l >> val(n))*pow(n >> val(n), -1, mask+1)) & mask
        b = 2*m-lam
        lhs = sum(x*binom(b-1-j, m-1) for j, x in t.items()) & mask
        assert lhs == rhs, (m, lhs, rhs)
        # Evaluate the complete partial fraction identity after clearing
        # 1/(m-1)!. Use integer products with one factor omitted.
        polynomial = [b-i for i in range(1, m)]
        top = factorial(m-1)
        full = 1
        for z in polynomial:
            full *= z
        part = sum(t.values())*full
        for i in range(1, m):
            minus, plus = (residue(t, i, sign, m) for sign in (-1, 1))
            assert val(minus) >= min(bits, val(m-lam+i))
            factor = (-1)**i*i*comb(m-1, i)
            part += factor*(plus*(full//(b-i))-minus*(full//(m-lam+i)))
        # Closed identity with truncated t is an equality over Q.
        assert part == top*sum(x*binom(b-1-j, m-1) for j, x in t.items())
        bin_v = min(bits, val(binom(b-1, m-1)))
        assert val(rhs) < bits and bin_v < bits
        if bin_v != val(rhs):
            bad.append((m, bin_v, val(rhs)))
    print("raw bracket vs Laurent vs cleared fractions", len(indices), "depths through",
          max(indices), "bits", bits)
    print("sample failures (depth, binomial valuation, actual valuation)", bad)


def evaluate(m, r):
    x = 0
    for u in reversed(r):
        x = (m*x+u) % 2**84
    return x


def Lambda(m, r):
    return 2*m*m*(m+1)*evaluate(m, r)


def first(k, q, delta, r):
    return k-Lambda(q*k+delta, r)//(2*q)


def lift(delta, q, target, bits, r):
    # Fixed-point iteration using the contracting part of F.
    assert bits <= 84
    k = target
    for _ in range(bits+1):
        h = (k+target-first(k, q, delta, r)) % (1 << bits)
        if k == h:
            return k
        k = h
    raise AssertionError("fixed point did not converge")


def lower(r):
    bits = 18
    for i in range(1, 33):
        x = -i
        for _ in range(bits):
            x = (Lambda(x, r)-i) % (1 << bits)
        assert val(x-Lambda(x, r)+i) >= bits
        _, t = expansion(x, bits)
        assert val(residue(t, i, -1, x)) >= bits
    print("lower cancellations", 32, "at", bits, "bits")


def thresholds(r):
    print("delta Q T  k_tie  k_strict  m_tie  m_strict")
    for delta in (0, -1):
        for a in range(1, 6):
            q = 1 << a
            bound = 3*q//2 + (a+1 if not delta else 2+2*(q == 4)-(q == 2))
            k0 = lift(delta, q, 1, bound+1, r)
            k1 = k0 ^ (1 << bound)
            assert val(first(k0, q, delta, r)-1) > bound
            assert val(first(k1, q, delta, r)-1) == bound
            assert min(k0, k1) >= 3 and max(k0, k1) < 2**(bound+1)
            print(delta, q, bound, k1, k0, q*k1+delta, q*k0+delta)
            if a <= 3:
                for k in (k0, k1):
                    m = q*k+delta
                    i = 2*q+2*delta
                    v = 3*q//2+(a+2*(q == 4)-1*(q == 2) if delta else 0)
                    _, t = expansion(m, v+2)
                    assert val(residue(t, i, 1, m)) == v


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    coeff = jets()
    small_residues()
    formula(coeff)
    lower(coeff)
    thresholds(coeff)
