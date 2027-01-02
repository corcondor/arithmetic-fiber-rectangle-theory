"""First dyadic bit of height-one words and the terminal-weight rectangle.

All polynomials in z over F_2 are packed as bitsets. No external dependency.
The 3 by 3 matrix certificate and the finite rational-function proof checks
are separate from word-by-word numerical examples.
"""
from functools import cache
from math import comb


def mask_parts(n):
    s = n
    while True:
        yield s
        if not s:
            return
        s = (s - 1) & n


def odd(k, n):
    return int(0 <= k <= n and k & n == k)


def first(x, n):
    if n == 0:
        return int(x > 0)
    if not x:
        return int(n in (1, 2))
    return (1 - (n * x & 1)) * odd(2 * n, x + n - 3)


def slot(b, n, j):
    """b is the terminal weight, n is the number of 3's."""
    return (odd(j, n) * first(b - 1, n) ^
            odd(j - 1, n - 1) * odd(3, 3 * n + b) * first(b - 1, n - 1))


def direct_word():
    @cache
    def h(w):
        if not w:
            return 1
        if 2 * w.count('Y') > len(w):
            return 0
        r = h(w[1:]) if w.startswith('Y') else 0
        for i in mask_parts(len(w) - 1):
            if w[i] == 'Y':
                r ^= conjugate(w[:i]) * tail(w[i+1:])
        return r

    @cache
    def tail(w):
        return sum(h(w[:i]) for i in mask_parts(len(w))
                   if 'Y' not in w[i:]) % 2

    @cache
    def conjugate(w):
        return sum(tail(w[:i]) * h(w[i:][::-1])
                   for i in mask_parts(len(w))) % 2
    return h


# Entries of R,E span the 16-dimensional divided-power ring modulo 2.
K = 16
ZERO = (0, 0, 0)
ONE = (1, 2, 4)
X = (2, 4, 0)
Y = (0, 0, 1)


def add(A, B):
    return tuple(x ^ y for x, y in zip(A, B))


def row(i, B):
    return ((B[0] if i & 1 else 0) ^
            (B[1] if i & 2 else 0) ^
            (B[2] if i & 4 else 0))


def mul(A, B):
    return tuple(row(i, B) for i in A)


def dp(A, B):
    C = [ZERO] * K
    for i in range(K):
        for j in mask_parts(K - 1 - i):
            C[i + j] = add(C[i + j], mul(A[i], B[j]))
    return C


def constant(A):
    return [A] + [ZERO] * (K - 1)


def certificate():
    S = [[0, 3, 4, 7, 8, 11], [0, 2, 4, 6, 10],
         [0, 2, 3, 4, 6, 7, 12, 15]]
    R = [tuple((1 << ((i + n) % 3)) if n in S[i] else 0 for i in range(3))
         for n in range(K)]
    E = [ONE, X, mul(X, X)] + [ZERO] * (K - 3)
    assert mul(E[2], X) == ZERO
    I = constant(ONE)
    V = constant(Y)
    inv = constant(ONE)
    for n in range(1, K):
        for i in mask_parts(n):
            if i:
                inv[n] = add(inv[n], mul(R[i], inv[n-i]))
    assert dp(R, inv) == dp(inv, R) == I
    H = dp(R, E)
    T = dp(dp(inv, V), H)
    assert dp(H, T) == [add(u, v) for u, v in zip(R[1:] + [ZERO], dp(V, R))]
    print('R in 16 slots, starting rows', *S)
    print('inverse, equation and terminal derivative verified')
    return R, H, T, dp(E, T)


def vecprod(v, A):
    return tuple((v[0] if A[0] & b else 0) ^
                 (v[1] if A[1] & b else 0) ^
                 (v[2] if A[2] & b else 0) for b in ONE)


def check_rational_series():
    R, H, T, ET = certificate()
    # There is one further scalar for the constant function 1.
    # 8 state entries, period 16. Compare to a rational series
    # with numerator of degree at most 16 and denominator at most 9.
    bound = K * 8 + 16
    F, G, U = [ZERO], [ZERO], [1]
    for m in range(bound):
        Fnew = ZERO
        Gnew = tuple(z << 1 for z in G[-1])
        for i in mask_parts(m & (K - 1)):
            j = m - i
            Fnew = add(Fnew, vecprod(F[j], ET[i]))
            Fnew = add(Fnew, vecprod(G[j], T[i]))
            Fnew = add(Fnew, vecprod((U[j], 0, 0), H[i]))
            Gnew = add(Gnew, vecprod(G[j], ET[i]))
            Gnew = add(Gnew, vecprod(F[j], T[i]))
            Gnew = add(Gnew, vecprod((U[j], 0, 0), R[i]))
            if j == 0:
                Fnew = add(Fnew, vecprod((1, 0, 0), R[i]))
                Gnew = add(Gnew, vecprod((1, 0, 0), H[i]))
        F.append(Fnew)
        G.append(Gnew)
        U.append(U[-1] << 1)
    # Coefficient of T^m in T P(T^3,Tz); each bit is a separate x.
    for m in range(bound + 1):
        direct = sum(first(m-1-3*n, n) << (m-1-3*n)
                     for n in range((m-1)//3 + 1))
        assert F[m][0] == direct, m
    print('rational identity orders 0..', bound, 'over F2[z] passed')


def test_words():
    h = direct_word()
    T = [[1]]
    tests = 0
    for w in range(1, 130):
        T.append([0] * (w + 1))
        for j in range(1, w + 1):
            T[w][j] = sum(comb(w-1, a) * T[w-1-a][j-1]
                           for a in range(1, w-j+1)) % 2
            b = h('X' * (w-j) + 'Y' * j)
            top = (w//2 - j + (j+1)//2 - 1)
            closed = odd((j-1)//2, top) if (w % 2 == 0 or j % 2) else 0
            assert T[w][j] == b == closed, (w, j)
            tests += 1
    print('height one, recurrence of partitions and binomial', tests)
    checks = 0
    for b in range(5, 36, 2):
        for n in range(17):
            alt = 0
            for j in range(n+1):
                v = h('XXY'*j + 'X'*(b-1) + 'Y' + 'XXY'*(n-j))
                assert v == slot(b, n, j), (b, n, j, v)
                if odd(j, n):
                    alt ^= v
                checks += 1
            if n:
                assert alt == (n == ((b-3) & -(b-3)))
    print('terminal slots from full words', checks)
    for b in [5, 7, 9, 11, 13, 19, 41, 67]:
        hits = []
        for n in range(1, 2*b+1):
            if sum(slot(b, n, j) for j in mask_parts(n)) % 2:
                hits.append(1 + n)
        assert hits == [1 + ((b-3) & -(b-3))]
        print('b', b, 'detected depth', *hits)
    for n in range(5):
        print('b 5 r', n+1, 'slots', ''.join(str(slot(5, n, j)) for j in range(n+1)))


if __name__ == "__main__":
    check_rational_series()
    test_words()
