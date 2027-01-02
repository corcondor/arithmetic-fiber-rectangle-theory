"""Compare the energy and its slope against one rational CM value at a time.

No prime cutoff. The indices of H and J can be large, so no polynomial
ring, factorial table or binomial integer of growing size is needed.
"""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "branches"))
from cm_pairs import CM, prime_divisors, coefficient, quadratic  # noqa: E402


def fast(p, k, s):
    """[X^k](4X^3-X/3+h)^d modulo h^2-s. Keep a common denominator."""
    d = (p-1)//2
    assert k in (p-1, p-2) and p >= 5
    a = (k-d+1)//2
    b, c = k-3*a, d-k+2*a
    assert 0 <= c <= 1
    if b < 0:
        return 0, 0
    parity = c
    num = pow(4, a, p)*pow(-3, -b, p)*((d-a) if c else 1) % p
    den = 1
    for i in range(1, a+1):
        num = num*(d+1-i) % p
        den = den*i % p
    acc = num
    factor = -108*s % p
    while b >= 3:
        f = (a+1)*(c+1)*(c+2) % p
        num = num*factor*b*(b-1)*(b-2) % p
        acc = (acc*f+num) % p
        den = den*f % p
        a, b, c = a+1, b-3, c+2
    assert den != 0
    v = acc*pow(den, -1, p) % p
    return (0, v) if parity else (v, 0)


def test():
    count = 0
    for p in range(5, 200):
        if list(prime_divisors(p)) != [p]:
            continue
        for k in (p-1, p-2):
            c = coefficient(p, k)
            for s in range(p):
                assert fast(p, k, s) == quadratic(c, s, p)
                count += 1
    print("direct coefficient comparisons:", count)


def main():
    test()
    hits, ss, tests = [], 0, 0
    print("-D n | j_D(1+729n)-1728 | factorization")
    for d, j in CM.items():
        n = d if d % 4 else d//4
        g = j*(1+729*n)-1728
        assert g
        f, factors = abs(g), []
        for p in prime_divisors(g):
            v = 0
            while f % p == 0:
                f //= p
                v += 1
            factors.append((p, v))
        assert f == 1
        print(d, n, "|", g, "|", " ".join(f"{p}^{v}" for p, v in factors))
        for p, _ in factors:
            if p < 5 or j*(j-1728) % p == 0:
                continue
            tests += 1
            s = (-n) % p
            assert s and (j*(1-729*s)-1728) % p == 0
            H = fast(p, p-1, s)
            J = fast(p, p-2, s)
            ok = H == (0, 0)
            ss += ok
            assert ok == (pow(s, (p-1)//2, p) == p-1)
            lam = tuple(x*pow(3, -1, p) % p for x in J)
            print("  p j H lambda", p, j % p, H, lam)
            if ok and lam[0] == 0 and (lam[1]**2-9) % p == 0:
                hits.append((p, d, j % p, s, lam[1]))
    print("smooth nonexceptional:", tests, "supersingular:", ss)
    print("slope equal to plus or minus three times h:", hits)
    assert hits == [(41, 67, 32, 15, 38)]


if __name__ == "__main__":
    main()
