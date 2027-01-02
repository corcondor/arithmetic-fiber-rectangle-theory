"""Independent path calculation directly in x, with no change of parameter.
Original question by Yuta Shibahara (corcondor). Joint research with AI.
"""

from flint import nmod_poly

p = 79
M = p * p
half = pow(2, -1, M)
m = 32 * M - 1


def poly(row):
    return nmod_poly(row, M)


def add(target, start, end, block, coeff, origin):
    for i in range(start, end):
        target[i] = (target[i] + coeff * int(block[i - origin])) % M


def series():
    w, y, c = [[0] * (m + 1) for _ in range(3)]
    w[1], y[1], c[1] = 1, 1, M - 1

    def solve(l, r):
        if r - l <= 48:
            for i in range(l, r):
                w[i] %= M
                y[i] = ((i + 1) * (2 * w[i] + y[i]) * half) % M
                c[i] = ((1 - 2 * i) * y[i]) % M
                for j in range(i + 1, r):
                    d = j - i
                    if d <= i:
                        w[j] += w[i] * c[d] + (0 if d == i else c[i] * w[d])
                    if d + 1 <= i:
                        y[j] += w[i] * w[d + 1] * (1 if d + 1 == i else 2)
            return
        k = (l + r) // 2
        solve(l, k)
        # Include every pair whose larger index lies in [l,k).
        # The second product only uses the smaller block to avoid duplicates.
        a, b = poly(w[l:k]), poly(c[l:k])
        h, h0 = min(k, r - l + 1), min(l, r - l + 1)
        z = a * poly(c[:h]) + b * poly(w[:h0])
        add(w, k, r, z, 1, l)
        z = a * (poly(w[:h]) + poly(w[:h0]))
        add(y, k, r, z, 1, l - 1)
        solve(k, r)

    w[2] = M - 1  # w[1] times c[1] before the first split
    solve(2, m + 1)
    W, Y = poly(w), poly(y)
    x = poly([0, 1])
    assert (W - x - W * (Y - 2 * x * Y.derivative())).truncate(m + 1) == 0
    assert (Y - W * W.derivative()).truncate(m + 1) == 0
    K = ((W**3) // (x * x)).truncate(m + 1)
    beta = ((W**2 * Y.derivative() - Y**2 * half) // x).truncate(m + 1)
    return K, beta


def reversed_path(K, beta):
    row, z = [0] * m, [0] * m
    k = list(map(int, K.coeffs()))
    k += [0] * (m + 1 - len(k))

    def solve(l, r):
        if r - l <= 48:
            for i in range(l, r):
                if i == 0:
                    z[i] = 1
                else:
                    a, b = (m - i) ** 2 * (m + 1 - i), i
                    while b % p == 0:
                        assert a % p == 0
                        a, b = a // p, b // p
                    z[i] = row[i] * 2 * a * pow(b, -1, M) % M
                for j in range(i + 1, r):
                    row[j] += z[i] * k[j - i]
            return
        mid = (l + r) // 2
        solve(l, mid)
        add(row, mid, r, poly(z[l:mid]) * poly(k[: r - l]), 1, l)
        solve(mid, r)

    solve(0, m)
    assert (poly(row) - K * poly(z)).truncate(m) == 0
    return int((beta * poly(z))[m])


if __name__ == "__main__":
    assert __debug__
    for exponent, m, expected in [
        (2, 199711, 4819),
        (2, 268916, 3713),
        (2, 393894, 1185),
        (3, 6241, 152234),
        (3, 43687, 84239),
        (3, 511762, 213271),
        (4, 162266, 2995782),
        (4, 655305, 20959980),
    ]:
        M = p**exponent
        half = pow(2, -1, M)
        k, beta = series()
        out = reversed_path(k, beta)
        assert out == expected
        print(m, "normalized residue", out, "mod", M)
