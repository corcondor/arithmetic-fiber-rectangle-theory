"""Independent complex Fourier test. Compare with the exact probability laws.
Original research questions by Yuta Shibahara (corcondor).
Joint research by Yuta Shibahara and AI. Python 3.10+, NumPy.
"""

import numpy as np
from math import comb
from itertools import product

p = 41
digits22 = [[32, 3], [3, 0, 36], [14, 31, 26, 3], [27, 16, 29, 19, 7]]
digits38 = [[22, 3], [39, 5, 13], [29, 40, 16, 22], [36, 20, 0, 40, 27]]


def phase(coeff, x, q):
    a = 0
    for v in reversed(coeff):
        a = (a * x + int(v)) % q
    return np.exp(2j * np.pi * (a / q))


def ps(x):
    return abs(np.fft.fft(x) / len(x)) ** 2


def branch(digits):
    return np.array(
        [
            sum(row[i] * p**j for j, row in enumerate(digits) if len(row) > i)
            for i in range(5)
        ],
        "int64",
    )


def tail(n, d):
    return (
        1
        if n <= 0
        else sum(comb(n + i - 1, i) * (1 - 1 / p) ** i for i in range(d)) / p**n
    )


def shifts(s, t):
    # After j differences terms up to degree j+1 only translate the
    # probabilities. Strip these terms before using the smaller cyclic group.
    for j, n, special in [(1, 4, 20), (2, 4, 2)]:
        size = p ** (n - 1 - j)
        x = np.arange(size, dtype="int64")
        for u in (0, 19, 20, 2):
            coeff = t + u * s
            coeff[: j + 2] = 0
            assert not any(coeff % p ** (j + 1))
            z = phase(coeff // p ** (j + 1), x, size)
            val = 0.0
            for step in product(range(size), repeat=j):
                v = z
                for d in step:
                    v = np.roll(v, -d) * v.conj()
                a = ps(v)
                val += float(a @ a)
            val /= size**j
            e = int(u == special)
            target = tail(n - j - 1 - e, j + 1 + e)
            assert abs(val - target) < 3e-12
            print("differences", j, "level", n, "u", u, "average", format(val, ".9f"))


def check_symmetry():
    # Q=41 and a composite register Q=7^2. Exhaust all modulations.
    for prime, n in ((41, 1), (7, 2), (5, 3)):
        q = prime**n
        x = np.arange(q, dtype="int64")
        target = (1 + n * (1 - 1 / prime) + n * (n + 1) / 2 * (1 - 1 / prime) ** 2) / q
        for eps in (0, 1):
            coeff = [5, 4, eps, 1, 0, 7]
            ans = 0.0
            for a in range(q):
                coeff[3] = 1 + a
                m = ps(phase(coeff, x, q))
                ans += float(m @ m) / q
            assert (abs(ans - target) < 1e-11) == (eps == 0)
            yy = phase(coeff, x, q)
            z = yy * yy[(-x) % q]
            assert target - ans >= (1 - abs(z.mean()) ** 2) / q - 1e-11
        print("symmetry criterion and deficit lower bound at dimension", q, "passed")


def check_wigner(s, t):
    # Cubic and quintic laws, retaining signs. The odd, reduced row
    # below at level five needs the fifth digit for the fifth power.
    def full(rows):
        G = np.fft.fft(rows, axis=1) / rows.shape[1]
        assert np.max(abs(G.imag)) < 1e-12
        return G.real

    q = p**3
    x = np.arange(q, dtype="int64")
    for u in (0, 19, 20):
        vec = phase(t + u * s, x, q)
        v = np.arange(p, dtype="int64")
        ref = np.fft.fft(phase([0, 0, 0, 1], v, p)).real / p
        raw = np.zeros_like(x, dtype=float)
        if u == 20:
            raw[0] = 1
        else:
            raw[:p] = ref
        raw.sort()
        for j in (0, 1, 5, 33):
            y = ((q + 1) // 2 * x) % q
            row = full((vec[(j + y) % q] * vec[(j - y) % q].conj())[None, :])[0]
            assert np.max(abs(np.sort(row) - raw)) < 1e-12
    q = p**5
    a = [39, 33, 33, 19, 25, 11]
    b = [16, 3, 36, 40, 4, 21]
    co = [int(c) + (w + 20 * z) * p**4 for c, w, z in zip(list(t + 20 * s) + [0], b, a)]

    def at(x):
        return sum(c * x**j for j, c in enumerate(co)) % q

    def slope(x):
        return sum(j * c * x ** (j - 1) for j, c in enumerate(co) if j) % q

    (x0,) = [
        r for r in range(p) if (co[3] + 4 * r * co[4] + 10 * r**2 * co[5]) % p**4 == 0
    ]
    W = []
    H = []
    for z in range(p):
        x = x0 + p * z
        vals = []
        for y in range(p):
            h = y * pow(2, -1, q) % q
            d = (at(x + h) - at(x - h) - y * slope(x)) % q
            assert not d % p**4
            vals.append(d // p**4)
        W.append(np.exp(2j * np.pi * (np.array(vals) / p)))
        H.append(
            phase(
                [0, 0, 0, z, 0, 36 * pow(16, -1, p) % p], np.arange(p, dtype="int64"), p
            )
        )
    observed = np.sort(full(np.array(W)).flatten())
    target = np.sort(full(np.array(H)).flatten())
    assert np.max(abs(observed - target)) < 1e-12
    assert abs(np.sum(observed**4) / p - tail(1, 3)) < 1e-12
    print(
        "signed Wigner rows at level 3 and reduced quintic ensemble at level 5 passed"
    )


def main():
    s = branch(digits22)
    t = branch(digits38)
    for n in (1, 2, 3, 4):
        q = p**n
        x = np.arange(q, dtype="int64")
        for u in (0, 19):
            prob = ps(phase(t + u * s, x, q))
            norm = float(prob.sum())
            assert abs(norm - 1) < 1e-12
            mask = np.flatnonzero(prob > 1e-20)
            slope = 3 * (1 + u) + (5 * p if u == 19 else 0)
            step = min(q, p ** (1 + (u == 19)))
            assert ((mask - slope) % step == 0).all()
            c = float(prob @ prob)
            chance = (1 + max(n - 2, 0) * (1 - 1 / p) if u == 19 else 1) / (q // step)
            assert abs(c - chance) < 2e-12 * chance
            expected = [1, 1, 40, 861][n - 1] if u == 19 else q // p
            assert len(mask) == expected
            print(
                "level",
                n,
                "u",
                u,
                "dimension",
                q,
                "nonzero",
                len(mask),
                "collision",
                format(c, ".10f"),
            )
            if u == 19 and n >= 3:
                freq = (np.arange(q // step) * step + slope) % q
                v = np.arange(q // step, dtype="int64")
                pure = ps(phase([0, 0, 0, 1], v, q // step))
                assert np.max(abs(np.sort(prob[freq]) - np.sort(pure))) < 1e-13
                if n == 3:
                    assert prob[30523] < 1e-25
        del x, prob
    shifts(s, t)
    check_symmetry()
    check_wigner(s, t)
    print("All complex Fourier tests passed")


if __name__ == "__main__":
    main()
