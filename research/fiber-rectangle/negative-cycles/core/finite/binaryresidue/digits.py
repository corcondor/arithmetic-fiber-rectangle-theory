"""Compare the inverse digits and the moving residue to independent data."""
from pathlib import Path
from series import inverse, val


def bit_tests(n=512):
    a, v, e, t = inverse(n)
    good = []
    for i in range(n+1):
        j = i//4
        expected = i % 4 == 0 and not (j & (8*j))
        for r in (a, v):
            assert 4*val(r[i]) >= 3*i
            assert (4*val(r[i]) == 3*i) == expected
        if i % 4 == 1:
            assert 4*val(a[i]) >= 3*i+5
        for r in (e, t):
            assert 4*val(r[i]) >= 3*i
        if expected:
            good.append(i)
    print("inverse degrees", 0, n, "equalities", len(good))
    print("  indices", *good)
    # Also compose W from a direct recurrence in the old x variable.
    w = [0, 1]
    for i in range(2, 55):
        w.append(sum((1-2*(i-j))*w[j]*k*w[k]*w[i+1-j-k]
                     for j in range(1, i) for k in range(1, i+1-j)))
    # W^2 W' = W*(WW'), and x(WW')' multiplies by i-j.
    # In both sums the (WW') index is i-j.
    def prod(x, y):
        return [sum(x[j]*y[i-j] for j in range(i+1)) for i in range(len(x))]
    x = [0, 1]+[-a[j] for j in range(len(w)-2)]
    u, u1 = [0]*len(w), [0]*len(w)
    for i in range(len(w)-1, -1, -1):
        u = prod(u, x)
        u[0] += w[i]
        u1 = prod(u1, x)
        if i+1 < len(w):
            u1[0] += (i+1)*w[i+1]
    assert u == [0, 1]+[0]*(len(w)-2)
    assert u1[:-1] == v[:len(w)-1]
    print("W(x(u)) through", len(w)-1, "and W'(x(u)) through", len(w)-2)


def jets(size=140, bits=84):
    """Newton rather than Lagrange interpolation, same saved sample input."""
    mask = 2**128-1
    path = Path(__file__).resolve().parents[1]/"momenttransfer/dyadic_window/samples.txt"
    xs, ys = [], []
    for line in path.read_text(encoding="utf-8").splitlines()[:size]:
        n, h, l, g, r = map(int, line.split())
        assert n == len(xs)
        xs.append(tuple(sum(((n >> (2*j+d)) & 1) << j for j in range(4)) for d in (0, 1)))
        ys.append(((h << 64)+l, (g << 64)+r))
    assert len(xs) == size and size in (105,140)

    def sub(x, y):
        return (x[0]-y[0]) & mask, (x[1]-y[1]) & mask

    def mul(x, y):
        a, b = x
        c, d = y
        return (a*c-b*d) & mask, (a*d+b*c-b*d) & mask

    # Denominators must be evaluated exactly before removing the common
    # power of 2. The unused high bits of the quotient can be arbitrary.
    for k in range(1, len(xs)):
        for i in range(len(xs)-1, k-1, -1):
            u, v = sub(ys[i], ys[i-1])
            a, b = (p-q for p, q in zip(xs[i], xs[i-k]))
            h = min(val(a), val(b))
            assert not ((u | v) & ((1 << h)-1))
            a >>= h
            b >>= h
            z = pow(a*a-a*b+b*b, -1, mask+1)
            ys[i] = mul((u >> h, v >> h), ((a-b)*z, -b*z))
    p = []
    for i in range(len(xs)-1, -1, -1):
        low = [mul(x, xs[i]) for x in p] + [(0, 0)]
        p = [sub(x, y) for x, y in zip([ys[i]]+p, low)]
    # Newton denominators, then the tail bound for monic reduction.
    loss = sum((size-1)//4**j for j in range(1, 6))
    assert loss == {105:33,140:44}[size] and bits <= 128-loss
    if size == 140:
        assert bits <= (3*size+6)//5
    else:
        assert bits <= (7*size+25)//8  # radius.md
    assert all(v % 2**bits == 0 for _, v in p)
    return [x % 2**bits for x,_ in p]


def sharp():
    r = jets()
    assert val(r[0]) == 2 and r[0] % 65536 == 33940
    hits = []
    for j in range(1, len(r)):
        v = min(84, val(r[j]))
        assert v >= min(84, (7*j+25)//8)
        if 7*j+18 < 8*84:
            q = j//16
            expected = bool(q and j % 16 == 2 and not q & (2*q))
            assert (8*v == 7*j+18) == expected
            if expected:
                hits.append((j, v))
    print("R coefficients modulo 2^84", len(r), "sharp pairs", hits)
    assert hits == [(18, 18), (34, 32), (66, 60), (82, 74)]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    bit_tests()
    sharp()
