"""First bit on balanced words. Standard Python 3.10+."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb, factorial as fac


def full(d):
    for ys in combinations(range(2 * d), d):
        w = ['X'] * (2 * d)
        for i in ys:
            w[i] = 'Y'
        yield ''.join(w)


def toggle(s, w):
    if w in s:
        s.remove(w)
    else:
        s.add(w)


def apply(P, B):
    """Right multiplication and a derivation. No sliding windows."""
    out = set()
    for w in P:
        for a in B:
            toggle(out, w + a)
            for j, x in enumerate(w):
                if x == 'X':
                    toggle(out, w[:j] + a + w[j:])
                    toggle(out, w[:j + 1] + a + w[j + 1:])
    return out


def slide(w, a, f):
    """Evaluate by deleting balanced windows, not inserting."""
    k = len(w) - 2 * a
    n = w[:2 * a].count('X')
    r = False
    for i in range(k + 1):
        if n == a:
            L = i > 0 and w[i - 1] == 'X'
            R = i == k or w[i + 2 * a] == 'X'
            if L != R:
                r ^= (w[:i] + w[i + 2 * a:]) in f
        if i < k:
            n += (w[i + 2 * a] == 'X') - (w[i] == 'X')
    return r


def synthetic(limit, terms, layer):
    """Exact characteristic-zero test with integral Magnus polynomials.

    The higher mixed terms below are artificial, not a Galois assertion.
    They test independence from coefficients beyond degree two.
    Solve H(5X,5Y)-H = H (f-1)(exp X-1,H^{-1}(exp Y-1)H).
    """
    H = {'': Q(1)}
    inv = {'': Q(1)}
    E = {c: {c * j: Q(1, fac(j)) for j in range(1, limit + 1)} for c in 'XY'}

    def mul(A, B, m, only=False):
        out = {}
        for a, x in A.items():
            for b, y in B.items():
                j = len(a) + len(b)
                if j <= m and (not only or j == m):
                    out[a + b] = out.get(a + b, 0) + x * y
        return {k: z for k, z in out.items() if z}

    total = 0
    for n in range(2, limit + 1):
        images = dict(X=E['X'], Y=mul(mul(inv, E['Y'], n - 1), H, n - 1))
        diff = {}
        for word, coeff in terms.items():
            term = H
            for i, c in enumerate(word, 1):
                term = mul(term, images[c], n - (len(word) - i), i == len(word))
            for w, z in term.items():
                diff[w] = diff.get(w, 0) + coeff * z
        H.update({w: z / (5 ** n - 1) for w, z in diff.items() if z})
        inv.update({w: -z for w, z in mul(H, inv, n, True).items()})
        odd = set()
        for w, z in H.items():
            if len(w) != n:
                continue
            m = min(w.count('X'), w.count('Y'))
            assert (4 ** m * fac(n) * z).denominator % 2
            c = 2 ** n * fac(n) * z
            if c.numerator % 2:
                odd.add(w)
            total += 1
        assert odd == (set() if n % 2 else layer[n // 2]), (n, odd)
    return total


def main():
    M = 10
    F = [{''}]
    print('d   ones  layer  admissible-ones  admissible-total')
    windows = stretches = 0
    for d in range(1, M + 1):
        S = apply(F[-1], ('XY', 'YX'))
        a = 1 << (d.bit_length() - 1)
        b = d & -d
        assert all(len(w) == 2 * d and w.count('X') == d for w in S)
        assert len(S) == comb(2 * d, d) if d == a else len(S) < comb(2 * d, d)
        assert 'X' * d + 'Y' * d in S
        if d != a:
            assert 'X' * (d - b) + 'Y' * (d - b) + 'X' * b + 'Y' * b not in S
        for w in full(d):
            assert slide(w, a, F[d - a]) == (w in S)
            windows += 1
        t = sum(w[0] == 'X' and w[-1] == 'Y' for w in S)
        print(d, len(S), comb(2 * d, d), t, comb(2 * d - 2, d - 1))
        assert (t == comb(2 * d - 2, d - 1)) == (a == d)
        F.append(S)
        u = 2
        while d % u == 0:
            for w in full(d // u):
                assert (w in F[d // u]) == (''.join(c * u for c in w) in S)
                stretches += 1
            u *= 2
    print('window checks', windows, 'stretches', stretches)
    test = {'XY': 1, 'YX': -1}
    for terms in (test, dict(test, XXY=7, YXXY=-1, XYY=3, YXYXX=8)):
        print('exact formal recursion through length 10, nonzero coefficients',
              synthetic(10, terms, F))
    print('weight 6: XXXYYY XXYYXY', *(int(w in F[3]) for w in ('XXXYYY', 'XXYYXY')))


if __name__ == "__main__":
    main()
