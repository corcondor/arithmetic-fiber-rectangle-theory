"""Check odd_extension.md using integer Lie recurrences, Python 3.10+."""
from math import comb, factorial

if not __debug__:
    raise RuntimeError("Enable assertions")


def valuation(n, p):
    assert n > 0
    i = 0
    while n % p == 0:
        n //= p
        i += 1
    return i


def values(A, B, depth, mod=0, seed=None):
    """F_1,...,F_depth, or (D+M)^j e_seed evaluated at E for 0<=j<depth."""
    C, E = A+1, B-A-1
    def reduce_int(a):
        return a % mod if mod else a
    def power(i, d):
        return pow(i, d, mod) if mod else i**d
    def d(i):
        return power(i, 2*A)
    g = [0, 1]
    for n in range(2, depth+1):
        g.append(reduce_int(sum(comb(n-2, i-1)*d(i)*(n-i-C*i)*g[i]*g[n-i]
                                for i in range(1, n))))
    if seed is None:
        h = [reduce_int(power(i, 2*B)*g[i]) for i in range(1, depth+1)]
        seed = 1
    else:
        h = [1]+[0]*(depth-1)
    f = [h[0]]
    for r in range(seed, seed+depth-1):
        out = h[1:]
        for n in range(len(out)):
            for j in range(n+1):
                i, l = r+j, n-j+1
                K = (C*i+E*l)*d(i+l)-(i+E*l)*d(l)
                out[n] += comb(n, j)*K*h[j]*g[l]
            out[n] = reduce_int(out[n])
        h = out
        f.append(h[0])
    return f, g[-1]


def digit_binom(top, bottom, p):
    ans = 1
    while bottom:
        ans *= comb(top % p, bottom % p)
        top //= p
        bottom //= p
    return ans % p


def predict(p, A, B, m):
    n = m-1
    assert 2*A % (p-1) == 0 and m <= p**valuation((A+1)*n+B, p)
    r = 1+(2*B-1) % (p-1)
    R = ((p+1)*n+r)*pow(1-p, -1, p**m) % (p**m)
    poly = [1]
    for j in range(1, r):
        out = [0]*(len(poly)+1)
        for i, a in enumerate(poly):
            out[i] += (1-j-i)*a
            out[i+1] += (j+i)*a
        poly = out
    z = 0
    for i, a in enumerate(poly):
        z += a*pow(-A, n, p)*digit_binom(R+i-1, n, p)
        if m % p == 0:
            z += a*(A+1)*pow(-A, n-1, p)*digit_binom(R+i-2, n-1, p)
    return z % p


def cmod(p, A, B, m):
    f = factorial(m-1)
    div = p**valuation(f, p)
    value = values(A, B, m, div*p)[0][-1]
    assert value % div == 0
    return value//div * pow(f//div, -1, p) % p


def run():
    for p in (3, 5, 7, 11):
        f, _ = values(1, 2, 3*p, p)
        _, gamma = values(1, 2, p+1, p)
        lam = [(gamma*i+values(1, 2, p+1, p, i)[0][-1]) % p for i in range(p)]
        assert all(f[i+p] == lam[(i+1) % p]*f[i] % p for i in range(2*p))
        print(f"p={p}, F_1..F_p={f[:p]}, lambda={lam}")
    total = 0
    for A in range(1, 6):
        for B in range(1, 6):
            if A == B:
                continue
            f, _ = values(A, B, 25)
            for m in range(2, 26):
                for p in (2, 3, 5, 7, 11, 13):
                    u = valuation(m*(m+1), p)
                    bound = sum((m-1)//p**r for r in range(1, u+1))
                    assert f[m-1] % p**bound == 0
                    total += int(bound > 0)
    print("Positive divisibility bounds checked:", total)
    total = multiples = units = 0
    for p in (3, 5, 7, 11, 13):
        for k in range(1, 7):
            A = k*(p-1)//2
            for B in range(1, 3*p):
                if A == B:
                    continue
                for m in range(2, 2*p+2):
                    if m > p**valuation((A+1)*(m-1)+B, p):
                        continue
                    z = predict(p, A, B, m)
                    assert z == cmod(p, A, B, m), (p, A, B, m, z)
                    total += 1
                    multiples += int(m % p == 0)
                    units += int(z != 0)
    print("Arbitrary b checks:", total, "p divides m:", multiples, "units:", units)
    for p in (5, 7, 11, 13, 17, 19):
        g = (p-1)//2
        u = g+1
        ell = 1+max(1, (3+g-1)//g)*g
        C, B = u*((p**ell-1)//(p-1)), u*(p*p+1)//2
        for s in (1, 2, 3):
            n = g*(p*p+1)*((p**(s*ell)-1)//(p**ell-1))
            assert C*n+B == p**(s*ell)*B
            k, t = (C-1)//g, (B-1)//g
            assert g*k == C-1 and g*t == B-1
            val = digit_binom((p*k+1)*n+p*t+2, n, p)*pow(1-C, n, p) % p
            assert val == pow(3*pow(8, -1, p), 2*s, p)
            if p <= 7 and s == 1:
                assert val == cmod(p, C-1, B, n+1)
                print(f"p={p}, (a,b,m)={(2*C-1,2*B+1,n+1)}, c mod p={val}")
    print("Fixed pairs, digit checks:", 6*3)


if __name__ == "__main__":
    run()
