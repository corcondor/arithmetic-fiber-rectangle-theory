"""CM class sums, the spin norm, and finite-field densities.

Original questions by Yuta Shibahara (corcondor).
Joint work by Yuta Shibahara and AI. Python 3.10+.
"""

from math import isqrt, gcd, comb, prod
from fractions import Fraction as Q
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "ordering"))
import orbits as cm  # noqa: E402
import spectrum as sp  # noqa: E402

if not __debug__:
    raise RuntimeError("The proofs require assertions.")


def remainder(a, b):
    c = a[:]
    while len(c) >= len(b):
        s = c[-1] / b[-1]
        for i, v in enumerate(b):
            c[len(c) - len(b) + i] -= s * v
        while c and not c[-1]:
            c.pop()
    return c


def valuations(A, B, r):
    # Basis [B X^k mod H], H=A^2-r B^2. Solve B R = -A mod H.
    n = len(A) * 2 - 2
    H = [Q(0)] * (n + 1)
    for i, u in enumerate(A):
        for j, v in enumerate(A):
            H[i + j] += u * v - r * B[i] * B[j]
    cols = [remainder([Q(0)] * k + list(map(Q, B)), H) for k in range(n)]
    cols.append(list(map(Q, [-t for t in A])))
    rows = list(map(list, zip(*(v + [Q(0)] * (n - len(v)) for v in cols))))
    for i in range(n):
        pos = next(j for j in range(i, n) if rows[j][i])
        rows[i], rows[pos] = rows[pos], rows[i]
        w = rows[i][i]
        rows[i] = [t / w for t in rows[i]]
        for j in range(n):
            if j == i:
                continue
            rows[j] = [t - rows[j][i] * u for t, u in zip(rows[j], rows[i])]
    c = [v[-1] for v in rows]
    assert c[-1] != 0
    v = list(map(Q, A)) + [Q(0)] * n
    for i, u in enumerate(B):
        for j, w in enumerate(c):
            v[i + j] += u * w
    f = remainder(v, H)
    assert not any(f)

    def count(j):
        assert j
        a = 0
        while j % 41 == 0:
            a += 1
            j //= 41
        return a

    e = [count(u.denominator) for u in c]
    print("41 denominator exponents", e, "maximum", max(e))
    return max(e), c


def split(r, d0):
    D = -d0 * r
    forms = cm.reduced(D)
    v = cm.whole(0)
    signs = []
    fac = {1: [cm.whole(1)], -1: [cm.whole(1)]}
    for a, b, c in forms:
        z = a if gcd(a, d0) == 1 else c
        assert gcd(z, d0) == 1
        y = cm.j_ball(a, b, D)
        genus = 1 if z % d0 == 1 else -1
        sign = genus if d0 == 4 else -genus
        v = cm.add(v, cm.times(y, sign))
        f = fac[genus]
        fac[genus] = [
            cm.add(u, cm.times(cm.mul(w, y), -1))
            for u, w in zip([cm.whole(0)] + f, f + [cm.whole(0)])
        ]
        signs.append("+" if sign == 1 else "-")
    sq = cm.exact_integer(cm.mul(v, v))
    h = isqrt(sq // r)
    assert sq == r * h * h and v[0] > v[2]
    assert len(fac[1]) == len(fac[-1])
    root = (isqrt(r * cm.S * cm.S), 0, 1)
    A = []
    B = []
    for a, b in zip(fac[1], fac[-1]):
        A.append(cm.exact_integer(cm.add(a, b)))
        num = cm.exact_integer(cm.mul(cm.add(a, cm.times(b, -1)), root))
        assert num % r == 0
        B.append(num // r)
    assert A[-1] == 2 and B[-1] == 0 and abs(B[-2]) == h
    print("D", D, "classes", len(forms), "signs", "".join(signs))
    print("multiplier", h, "mod 41^2", h % 1681, "square mod 41", sq % 41)
    print("A", *A)
    print("B", *B)
    if D == -1924:
        assert h % 1681 == 1230 and all(t % 41 == 0 for t in B)
        print("A/2 mod 41 roots", roots(A))
    e, _ = valuations(A, B, r)
    assert e == {-39: 0, -111: 2, -1443: 0, -148: 0, -1924: 5}[D]
    return h


def signatures():
    for r in (13, 37, 481):
        split(r, 3)
    for r in (37, 481):
        split(r, 4)


def roots(A, p=41):
    a = [t % p for t in A]
    hit = {}
    for x in range(p):
        e = 0
        while len(a) > 1:
            b = [0] * len(a)
            for i in range(len(a) - 1, 0, -1):
                b[i - 1] = (a[i] + x * b[i]) % p
            if (a[0] + x * b[0]) % p:
                break
            e += 1
            a = b[:-1]
        if e:
            hit[x] = e
    return hit


def hasse():
    p = 41
    # v=40-3u, w=20-u-v. Factor out A from A^v B^w.
    c = [comb(20, u) * comb(20 - u, 40 - 3 * u) % 41 for u in range(10, 14)]
    jets = []
    for j in range(p):
        found = False
        for a in range(p):
            for b in range(p):
                disc = (4 * a**3 + 27 * b * b) % p
                if not disc:
                    continue
                if 1728 * 4 * a**3 % p != j * disc % p:
                    continue
                h = sum(c[i] * a ** (10 - 3 * i) * b ** (2 * i) for i in range(4)) % p
                if not h:
                    found = True
        if found:
            jets.append(j)
    assert jets == [0, 3, 28, 32] and c == [10, 3, 30, 5]
    print("Hasse coefficients", c, "j", jets)
    return jets


def pell():
    D = 3367
    a, b = 9996473852, 172276197
    assert a * a - D * b * b == 1 and a % 14 == 8 and b % 2
    # Bound using eta + 1/eta = 2a.
    limit = isqrt((6 * (a + 1)) // (4 * D))
    init = []
    for y in range(1, limit + 1):
        u = D * y * y - 3
        x = isqrt(u)
        if x * x == u:
            init.append((x, y))
    assert init == [(58, 1)]
    print("Pell limit", limit, "seeds up to signs", init)
    x, y = 58, 1
    for h in range(3):
        assert x * x - D * y * y == -3 and x % 14 == 2
        k = (x - 2) // 14
        assert 28 * k * k + 8 * k + 1 == 481 * y * y
        print("h", h, "k", k, "N", 8 * k + 1, "conductor", y)
        for _ in range(2):
            x, y = a * x + D * b * y, b * x + a * y
    for q in (13, 37, 41, 481):
        w = [k for k in range(q) if (28 * k * k + 8 * k + 1) % q == 0]
        print("mod", q, "classes", w)
        assert w == {13: [4, 5], 37: [1, 4], 41: [], 481: [4, 186, 226, 408]}[q]
    assert all((2 * N * N + 1) % q for q in (13, 37) for N in range(q))
    assert all(
        (T * T - 2 * N * N) % 121 != (-1441) % 121
        for T in range(121)
        for N in range(121)
    )
    assert 4 * ((33**2 + 1) // 2) - 16**2 == 1924
    # With any integral traces, list every case 9<=N<=33.
    for n in range(9, 34, 8):
        z = 2 * (n * n + 1)
        rows = [
            (t, t * t - z, gcd(t * t - z, 481))
            for t in range(isqrt(z - 1) + 1)
            if gcd(t * t - z, 481) > 1
        ]
        print("variable trace N", n, rows)
    # Reduce a positive solution of 2N^2-T^2 = d-2 to a least N
    # by multiplying T+N*sqrt(2) with 3-2*sqrt(2), T>=0.
    hits = []
    for d in range(13, 417, 13):
        if d % 4 not in (0, 3):
            continue
        for n in range(1, isqrt(d - 2) + 1):
            u = 2 * n * n - (d - 2)
            if u < 0 or isqrt(u) ** 2 != u:
                continue
            for t in {isqrt(u), -isqrt(u)}:
                x, y = t, n
                for _ in range(4):
                    if y % 8 == 1:
                        hits.append((d, t, n, x, y))
                    x, y = 3 * x + 4 * y, 2 * x + 3 * y
                assert (x - t) % 8 == 0 and (y - n) % 8 == 0
    print("first discriminant divisible by 13", hits)
    assert {s[0] for s in hits} == {416}


def local():
    total = 0
    for p in (5, 7, 13, 17, 19, 23, 29, 31, 37, 41, 43):
        for z in range(1, p):
            orders = [
                int((2 * z - 3 * u) % p == 0)
                + sum(
                    1 + int((-6 * z * b + 66 * (z - b) * u) % p == 0)
                    for b in range(1, z)
                    if (4 * b**3 - 6 * z * b * u + 33 * (z - b) * u * u) % p == 0
                )
                for u in range(1, p)
            ]
            assert gcd(2 * z - 1, *orders) == 1
            total += 1
    print("small local checks", total)


def ev(x, d=12):
    a = x * 10**d // 1
    return f"{a // 10**d}.{a % 10**d:0{d}d}"


def density():
    # Direct check at 41. Use the finite-field norm test in Part XVI.
    L = sp.direct(39)[0]
    successes = []
    bad = []
    for m in range(3, 40, 2):
        f = cm.trim([x % 41 for x in L[m]])
        assert f
        if (
            len(f) != m
            or len(cm.monic_gcd(f, [(j * x) % 41 for j, x in enumerate(f) if j])) != 1
        ):
            bad.append(m)
        f = [v * pow(f[-1], -1, 41) % 41 for v in f]
        # Strip the irreducibles in order of increasing degree.
        x = [0, 1]
        h = x
        good = True
        for j in range(1, m):
            if len(f) == 1:
                break
            z = h
            for _ in range(40):
                h = cm.rem(cm.modmul(h, z, 41), f)
            g = cm.monic_gcd(f, cm.plus(h, x, -1))
            while len(g) > 1:
                # Multiplicity parity is the only constraint for odd degree.
                k = 0
                while not cm.rem(f, g):
                    a = f[:]
                    b = [0] * (len(a) - len(g) + 1)
                    for i in range(len(b) - 1, -1, -1):
                        b[i] = a[len(g) - 1 + i]
                        for offset, v in enumerate(g):
                            a[i + offset] = (a[i + offset] - b[i] * v) % 41
                    assert not any(a)
                    f = b
                    k += 1
                g1 = cm.monic_gcd(f, g)
                if j % 2 and k % 2 and len(g1) < len(g):
                    good = False
                g = g1
                if len(f) > 1:
                    h = cm.rem(h, f)
        assert len(f) == 1
        if good:
            successes.append(m)
    print("41 successes", successes, "bad reduction rows", bad)
    assert successes == [3, 9, 27, 39] and bad == [17, 21]
    for d in (19, 128):
        P = [Q(comb(2 * i, i), 4**i) for i in range(1, d + 1)]
        mu = sum(P)
        assert mu == (2 * d + 1) * P[-1] - 1
        print(
            "orders up to",
            2 * d + 1,
            "mean",
            ev(mu),
            "variance",
            ev(sum(u * (1 - u) for u in P)),
        )
        if d == 19:
            event = prod(
                u if 2 * i + 1 in successes else 1 - u for i, u in enumerate(P, 1)
            )
            f = [Q(1)]
            for u in P:
                f = [(1 - u) * a + u * b for a, b in zip(f + [0], [0] + f)]
            assert sum(f) == 1 and sum(i * u for i, u in enumerate(f)) == mu
            print("exact set", event, ev(event, 14))
            print("exactly four", ev(f[4], 14), "all counts", *[ev(x, 7) for x in f])


def trans(form, p):
    # Compose with the unique ramified class over p.
    a, b, c = form
    assert p in [2, 13, 37] and cm.D == -1924
    if a % p == 0:
        a, b, c = c, -b, a
    assert a % p
    for n in range(p):
        w = b + 2 * a * n
        if (w * w - cm.D) % (4 * a * p) == 0:
            return cm.reduce_form(a * p, w)
    raise AssertionError


def eigensets():
    old = cm.D
    cm.D = -1924
    forms = cm.reduced(cm.D)
    js = [cm.j_ball(a, b, cm.D) for a, b, c in forms]
    signs = [1 if (a if a % 2 else c) % 4 == 1 else -1 for a, b, c in forms]
    P = [list(range(16))]
    for p in (2, 13, 37):
        t = [forms.index(trans(q, p)) for q in forms]
        assert [t[i] for i in t] == P[0]
        P.append(t)
        print("p", p, t)
    P[3] = [P[1][i] for i in P[2]]
    assert P[2] == [forms.index(trans(q, 37)) for q in forms]
    assert all(
        sum(abs(v) for v in z[:2]) + z[2] < (js[0][0] - js[0][2]) // 16 for z in js[1:]
    )

    # Translate by a norm-seven ideal with b = 1 mod 7.
    def byseven(q):
        a, b, c = q
        if a % 7 == 0:
            if c % 7:
                a, b, c = c, -b, a
            else:
                a, b, c = a + b + c, b + 2 * c, c
        assert a % 7
        v = (1 - b) * pow(2 * a, -1, 7) % 7
        return forms.index(cm.reduce_form(7 * a, b + 2 * a * v))

    f = [byseven(q) for q in forms]

    def times(t, u):
        return [t[x] for x in u]

    start = P[0]
    G = []
    for i in range(8):
        G.extend([start, times(start, P[1])])
        assert times(f, P[1]) == times(P[1], f)
        start = times(f, start)
    assert start == P[0] and G[8] == P[3] and G[9] == P[2]
    assert sorted(t[0] for t in G) == P[0]
    assert all(signs[t[j]] == signs[t[0]] * signs[j] for t in G for j in P[0])
    ker = [i for i, t in enumerate(G) if signs[t[0]] == 1]
    assert ker == [0, 1, 4, 5, 8, 9, 12, 13]
    print("norm 7 class", f)
    print("positive genus", ker)

    def measure(terms, sub=(0,)):
        r = 481
        fac = {1: [cm.whole(1)], -1: [cm.whole(1)]}
        for i, genus in enumerate(signs):
            if i > min(G[u][i] for u in sub):
                continue
            y = cm.whole(0)
            for t, indices in terms:
                y = cm.add(y, cm.times(js[indices[i]], t))

            f = fac[genus]
            fac[genus] = [
                cm.add(u, cm.times(cm.mul(w, y), -1))
                for u, w in zip([cm.whole(0)] + f, f + [cm.whole(0)])
            ]
        root = (isqrt(r * cm.S * cm.S), 0, 1)
        A = []
        B = []
        for a, b in zip(fac[1], fac[-1]):
            A.append(cm.exact_integer(cm.add(a, b)))
            num = cm.exact_integer(cm.mul(cm.add(a, cm.times(b, -1)), root))
            assert num % r == 0
            B.append(num // r)
        assert all(u % 41 == 0 for u in B)
        return A, [u // 41 for u in B]

    def lagrange(cs, t):
        a = [0] * len(cs[0])
        for j, f in enumerate(cs):
            v = (
                prod((t - i) * pow(j - i, -1, 41) for i in range(len(cs)) if i != j)
                % 41
            )
            a = [(x + v * y) % 41 for x, y in zip(a, f)]
        return a

    def simple(A, B):
        return cm.monic_gcd(
            cm.trim([x % 41 for x in A]), cm.trim([x % 41 for x in B])
        ) == [1]

    for sub in (
        [0, 1],
        [0, 9],
        [0, 8],
        [0, 1, 8, 9],
        [0, 4, 8, 12],
        [0, 5, 8, 13],
        ker,
    ):
        x, y = measure([(1, G[u]) for u in sub], sub)
        print("subgroup", sub, "roots", roots(x))
        e, poly = valuations(x, [41 * v for v in y], 481)
        assert e == (3 if sub == [0, 1] else 1)
        if sub == [0, 9]:
            print("pair A0", *x)
            print("pair B1", *y)
            t = [41 * u for u in poly]
            assert all(u.denominator % 41 for u in t)
            print("pair polynomial for 41 sqrt(481)", *t)
    for i, name in enumerate([2, 13, 26], 1):
        print("class", name, forms[P[i][0]])
        A, B = zip(*(measure([(1, P[0]), (j, P[i])]) for j in range(9)))
        vals = []
        for t in range(41):
            a = lagrange(A, t)
            b = lagrange(B, t)
            if simple(a, b):
                vals.append(t)
        print("optimal slopes", vals)
        assert (
            vals
            == [
                [],
                [],
                [
                    2,
                    3,
                    5,
                    6,
                    7,
                    9,
                    10,
                    13,
                    14,
                    16,
                    18,
                    19,
                    20,
                    21,
                    22,
                    26,
                    28,
                    30,
                    32,
                    33,
                    34,
                    35,
                    37,
                    39,
                    40,
                ],
            ][i - 1]
        )
        if i == 3:
            print("u=2", roots(A[2]), B[2][-2] % 41)
            assert valuations(A[2], [41 * v for v in B[2]], 481)[0] == 1
    cm.D = old


def main():
    signatures()
    eigensets()
    hasse()
    pell()
    local()
    density()


if __name__ == "__main__":
    main()
