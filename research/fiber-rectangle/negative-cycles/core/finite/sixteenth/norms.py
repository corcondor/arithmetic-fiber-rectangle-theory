"""Certificates for norms.md. Python >=3.10, standard library only."""
from math import factorial, gcd, lcm, isqrt
from pathlib import Path

here = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError('Assertions required')


def jet(N):
    W = [0, 1]
    V = [0]
    for i in range(1, N + 1):
        if i > 1:
            W.append(sum((1 - 2*j)*W[i-j]*V[j] for j in range(1, i)))
        V.append(sum(j*W[j]*W[i-j+1] for j in range(1, i+1)))
    B = W
    for _ in range(3):
        B = [sum(W[i]*(j-i+1)*B[j-i+1] for i in range(1, j+1))
             for j in range(N+1)]
    sq = [sum(W[i]*W[j-i] for i in range(1, j)) for j in range(N+2)]
    K = [0]+[sum(W[i]*sq[j+2-i] for i in range(1, j+1)) for j in range(1, N+1)]
    return W, B, K


def direct(N):
    W, B, K = jet(N)
    # H_{n+1}=(P_t-n)H_n. Each row holds ascending t powers.
    h = [[]] + [[0]*(j-1)+[B[j]] for j in range(1, N+1)]
    L = [[], [1]]
    for n in range(1, N):
        for j in range(N, n, -1):
            y = [(j-n)*v for v in h[j]]
            for i in range(n, j):
                c = 2*(j+1)*i*i*K[j-i]
                for k, v in enumerate(h[i]):
                    y[k+j-i-1] += c*v
            h[j] = y
        m = n+1
        L.append([4**n*v for v in h[m]])
        assert L[m][0] == 8**n*factorial(n)**2*factorial(m+1)//2
        assert L[m][-1] == 4**n*factorial(n)*B[m]
        assert all((-1)**i*c > 0 for i, c in enumerate(L[m]))
    assert L[3] == [16*192, -16*984, 16*900]
    return L, W, B, K


def matrix_check(L, W, B, K, M):
    # Form a=(x/W)^3 and F=x((W')^2/W+2W'') directly.
    a, u, F = [1], [1], []
    for n in range(1, M):
        a.append(-sum(a[i]*K[n+1-i] for i in range(n)))
        u.append(-sum(u[i]*W[n+1-i] for i in range(n)))
    dsq = [sum(i*W[i]*(j+2-i)*W[j+2-i] for i in range(1, j+2)) for j in range(M)]
    for n in range(M):
        F.append(sum(u[i]*dsq[n-i] for i in range(n+1))+2*n*(n+1)*W[n+1])
        assert sum(F[i]*K[n+1-i] for i in range(n+1))*(n+2) == 2*B[n+1]
    for m in range(2, M+1):
        I = range(1, m)
        scale = lcm(*(2*(j+1)*j*j for j in I))
        d = [0]+[scale*(m-j)//(2*(j+1)*j*j) for j in I]
        C = [[d[j]*((a[i+1-j] if i+1 >= j else 0)-(F[i] if j == 1 else 0))
              for j in I] for i in I]
        if m == 3:
            assert scale == 24 and C == [[120, 1], [-2340, 3]]
        # Newton identities for det(I-t*scale*C_m)
        powers = [0]
        coeff = [1]
        X = C
        cols = list(zip(*C))
        for n in I:
            powers.append(sum(X[i-1][i-1] for i in I))
            c, r = divmod(-sum(powers[j]*coeff[n-j] for j in range(1, n+1)), n)
            assert not r and c*L[m][0] == L[m][n]*scale**n
            coeff.append(c)
            if n+1 < m:
                X = [[sum(x*y for x,y in zip(row, col)) for col in cols] for row in X]
    print('Hessenberg traces and coefficients verified through m', M)


# Polynomials in ascending order. [] denotes zero. Work modulo p.
def trim(f, p):
    f = [c % p for c in f]
    while f and not f[-1]:
        f.pop()
    return f


def monic(f, p):
    f = trim(f, p)
    if not f:
        return []
    c = pow(f[-1], -1, p)
    return [x*c % p for x in f]


def divide(f, h, p):
    assert h and h[-1] == 1
    r, q = f[:], []
    while len(r) >= len(h):
        c = r.pop() % p
        q.append(c)
        if c:
            off = len(r)-len(h)+1
            for i, x in enumerate(h[:-1]):
                r[off+i] -= c*x
    return trim(q[::-1], p), trim(r, p)


def pgcd(f, g, p):
    f, g = monic(f, p), monic(g, p)
    while g:
        f, g = g, monic(divide(f, g, p)[1], p)
    return f


def mul(f, g, p):
    r = [0]*(len(f)+len(g)-1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            r[i+j] += a*b
    return trim(r, p)


def frobenius_diffs(f, p):
    """Yield X^(p^i)-X mod f, for i=1,...,deg f, by a linear map."""
    n = len(f)-1
    base = divide([0]*p+[1], f, p)[1]
    columns = [[1]]
    for _ in range(1, n):
        columns.append(divide(mul(columns[-1], base, p), f, p)[1])
    rows = list(zip(*(a+[0]*(n-len(a)) for a in columns)))
    x = divide([0,1], f, p)[1]
    y = x+[0]*(n-len(x))
    for _ in range(n):
        y = [sum(a*b for a, b in zip(row,y)) % p for row in rows]
        w = y[:]
        for i, c in enumerate(x):
            w[i] -= c
        yield trim(w, p)


def norm_index(f, p):
    """Compute gcd of degree times multiplicity over irreducible factors."""
    f = monic(f, p)
    assert f and len(f)-1 < p
    if len(f) == 1:
        return 0
    index = 0
    remain = f
    for degree, w in enumerate(frobenius_diffs(f, p), 1):
        group = pgcd(remain, w, p)
        if len(group) == 1:
            continue
        assert (len(group)-1) % degree == 0
        multiplicity = 0
        while len(group) > 1:
            remain, rem = divide(remain, group, p)
            assert not rem
            nxt = pgcd(remain, group, p)
            multiplicity += 1
            if len(nxt) < len(group):
                index = gcd(index, degree*multiplicity)
            group = nxt
        if len(remain) == 1:
            break
    assert remain == [1]
    return index


def multiplier(r, K, p):
    # Reversed composition recurrence in F_p[t]
    z = [[1]]
    for j in range(1, p+1):
        c = [0]*j
        for i in range(j):
            for k, w in enumerate(z[i]):
                c[k+j-i-1] += w*K[j-i]
        if j == p:
            return trim([-8*r*r*(r+1)*v for v in c], p)
        d = 2*(r-j)**2*(r-j+1)*pow(j, -1, p)
        z.append(trim([v*d for v in c], p))


def mod41(L, K):
    p = 41
    print('r, deg(L_r), deg(M_r), index of L_r, index of M_r, degree gcd, L_r(1), M_r(1)')
    for r in range(1, p+1):
        base, M = trim(L[r], p), multiplier(r, K, p)
        assert mul(base, M, p) == trim(L[r+p], p)
        if r == p-1:
            assert not M and not base
            print('40 both polynomials zero')
            continue
        i = norm_index(base, p)
        a = sum(base) % p
        if r == p:
            assert not M and i == 1 and a == 7
            print('41 L_41 index 1, L_41(1)=7, M_41 zero')
            continue
        j = norm_index(M, p)
        g = len(pgcd(base, M, p))-1
        b = sum(M) % p
        print(r, len(base)-1, len(M)-1, i, j, g, a, b)
        assert i == (0 if r == 1 else 2 if r in (3,9,27,39) else 3 if r in (4,19) else 1)
        assert j == (2 if r in (7,10,37) else 1)
        assert not g and a and ((b == 0) == (r in (22,38)))
        assert len(M) == 41 and M[:2] == [0,0] and M[2] == -66*r*(r+1) % p
    assert [pow(3, j, 41) for j in range(8)] == [1,3,9,27,40,38,32,14]


def prime(p):
    return p >= 2 and all(p % i for i in range(2, isqrt(p)+1))


def factor_check(L):
    rows = (here/'odd_factors.txt').read_text().splitlines()
    assert len(rows) == 50
    for m, line in enumerate(rows):
        expected = 5+2*m
        r, p, *factor = map(int, line.split())
        assert r == expected and p > r+1 and prime(p)
        assert factor[-1] == 1 and all(0 <= a < p for a in factor)
        assert not divide(L[r], factor, p)[1] and L[r][0] % p
        d = len(factor)-1
        assert d % 2 == 1 and 2*d > r-1
        tests = {d//q for q in range(2, d+1) if not d % q and prime(q)}
        for i, w in enumerate(frobenius_diffs(factor, p), 1):
            if i in tests:
                assert pgcd(factor, w, p) == [1]
        assert i == d and not w
    print('odd irreducible factor of degree > (m-1)/2, all 50 odd m from 5 through 103')


def squarefree(n):
    return all(n % (i*i) for i in range(2, isqrt(abs(n))+1))


def fundamental(d):
    return d not in (0,1) and (d % 4 == 1 and squarefree(d) or
                               d % 4 == 0 and d//4 % 4 in (2,3) and squarefree(d//4))


def cover():
    Ds = [d for d in range(-5000,5001) if fundamental(d)]
    assert len(Ds) == 3040
    print('quadratic discriminants',len(Ds))
    print('odd lower, lowest prime, number of primes, next odd lower')
    lo = 105
    bins = 0
    while lo < 16_000_000_001:
        rem, count = Ds[:], 0
        for p in range(lo-2, 11, -2):
            if not prime(p):
                continue
            assert p > (lo+1)//2
            rem = [d for d in rem if pow(d, p//2, p) != p-1]
            count += 1
            if not rem:
                break
        assert not rem
        print(lo, p, count, 2*p-1)
        lo = 2*p-1
        bins += 1
    assert bins == 32 and lo == 16_269_788_265
    print('covered odd intervals', bins)


if __name__ == '__main__':
    L, W, B, K = direct(103)
    matrix_check(L, W, B, K, 32)
    mod41(L, K)
    factor_check(L)
    cover()
