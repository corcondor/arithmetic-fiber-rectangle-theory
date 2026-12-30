"""Exact certificate on the quadratic grid. Python 3.10+, standard library.

Run python -B grid.py. All coefficients are integers. The signs agree with
fourth.pdf (in particular [y3*y4**7] E = +1). No period approximation.
"""
from functools import cache
from math import comb, factorial

ORDER = 8
COEFF = -12005723569, 29341464528
SCALE = 2359296
A, E = 'A', 'E'


def ad(n, seed):
    for _ in range(n):
        seed = A, seed
    return seed


P, Q = ad(5, E), (E, ad(1, E))


@cache
def length(t):
    return (4 if t == E else 1) if isinstance(t, str) else sum(map(length, t))


def add(a, b, scale=1):
    return tuple(x+scale*y for x, y in zip(a, b))


def mul(a, b, *more):
    out = [0]*len(a)
    for i, x in enumerate(a):
        if x:
            for j in range(len(a)-i):
                out[i+j] += x*b[j]
    return mul(out, *more) if more else tuple(out)


def grid(order):
    """Return a cached kernel for values on arbitrary subsequences of Y."""
    zero = (0,)*(order+1)

    @cache
    def point(i):
        return tuple(comb(2*k, k)//(k+1)*i**(k+1) for k in range(order+1))

    @cache
    def gap(i, j):
        return add(point(j), point(i), -1)

    @cache
    def seed(indices):
        answer = zero
        for i in range(5):
            a, b, c, d, e = indices[i:]+indices[:i]
            u, v, w = gap(d, e), gap(b, c), gap(d, c)
            q = add(mul(v, v), mul(u, u), -1)
            l, h = add(w, u, -1), add(w, u)
            answer = add(answer, mul(u, v, q, q, q))
            answer = add(answer, mul(gap(a, b), w, u, l, l, h, h, h))
        return answer

    def circle(f, g, I):
        # Brown (6.3), using the antipode to pair adjacent insertions.
        a, b = length(f), length(g)
        value = mul(kernel(g, I[:b+1]), kernel(f, I[b:]))
        for j in range(b):
            diff = add(kernel(f, I[j:j+a+1]), kernel(f, I[j+1:j+a+2]), -1)
            value = add(value, mul(diff, kernel(g, I[:j+1]+I[j+a+1:])))
        return value

    @cache
    def kernel(t, I):
        if t == A:
            x = gap(*I)
            return mul(x, x)
        if t == E:
            return seed(I)
        if isinstance(t, str):
            x = gap(*I)
            return mul(*(x,)*int(t))
        f, g = t
        return add(circle(f, g, I), circle(g, f, I), -1)

    def reset():
        kernel.cache_clear()
        seed.cache_clear()

    return kernel, reset


def leading(t):
    """Direct value, including a check of the predicted vanishing orders."""
    k = length(t)
    kernel, reset = grid(k)
    q = kernel(t, tuple(range(k+1)))
    assert not any(q[:k-1])
    reset()
    return q[k-1:]


def marked_kernel(r, kernel):
    # One marked jump r+1 in a list of nine unit jumps.
    for i in range(9):
        I = tuple(j+r*(j > i) for j in range(10))
        yield add(tuple(COEFF[0]*v for v in kernel(P, I)), kernel(Q, I), COEFF[1])


def response(r, s, marked):
    # v(lambda*i)**(4*r+2*s), evaluated before the long jump.
    out = (0,)*(ORDER+1)
    for i, row in enumerate(marked):
        amp = [1]
        for j in range(1, ORDER+1):
            v, rem = divmod(amp[-1]*(4*i)*(2*r+s+j-1), j)
            assert not rem
            amp.append(v)
        out = add(out, mul(amp, row))
    assert not any(out[:ORDER])
    return out[-1]


def difference_table(values):
    while values:
        yield values[0]
        values = [y-x for x, y in zip(values, values[1:])]


def coefficients(values):
    """Integer coefficients of a polynomial sampled at 0,1,... ."""
    row = [0]*len(values)
    fall = [1]
    for i, d in enumerate(difference_table(values)):
        v, rem = divmod(d, factorial(i))
        assert not rem
        for j, z in enumerate(fall):
            row[j] += v*z
        fall = add((0, *fall), (*fall, 0), -i)
    return row


def shift(coeff, start):
    return [sum(comb(j, i)*start**(j-i)*coeff[j] for j in range(i, len(coeff)))
            for i in range(len(coeff))]


def certificate():
    # Degrees at most 26 in r and 8 in s before any simplification.
    kernel, reset = grid(ORDER)
    rows = []
    for r in range(27):
        marked = tuple(marked_kernel(r, kernel))
        rows.append(coefficients([response(r, s, marked) for s in range(9)]))
        reset()
    result = []
    for j, col in enumerate(zip(*rows)):
        c = coefficients(col)
        assert c[0] == 0 and not any(c[19-j:])
        # Divide by SCALE*r*(r+10) in Z[r,s].
        q = []
        v = 0
        for x in reversed(c[2:19-j]):
            v = x-10*v
            u, rem = divmod(v, SCALE)
            assert not rem
            q.append(u)
        assert 10*v == c[1]
        result.append(q[::-1]+[0]*j)
    assert len(result) == 9 and len(result[0]) == 17
    return result


def evaluate(coeff, r, s):
    return sum(c*r**i*s**j for j, row in enumerate(coeff)
               for i, c in enumerate(row))


def check_positive(T, a, b):
    first = [shift(row, a) for row in T]
    second = [shift(col, b) for col in zip(*first)]
    pos = []
    for i, col in enumerate(second):
        for j, c in enumerate(col):
            if i+j <= 16:
                assert c > 0, (i, j, c)
                pos.append(c)
            else:
                assert c == 0
    assert len(pos) == 117
    print('T(r+%d,s+%d): positive coefficients, minimum, constant' % (a, b),
          len(pos), min(pos), second[0][0])


def main():
    u, v = leading(P), leading(Q)
    assert u[0] == -18460053305347276800 and v[0] == -7553348158252646400
    assert not any(add(tuple(COEFF[0]*x for x in u), v, COEFF[1]))
    print('L_P, L_Q, L_C', u[0], v[0], 0)
    T = certificate()
    print('T, ascending powers of s in rows and r in columns')
    for j, row in enumerate(T):
        print(j, *row[:17-j])
    check_positive(T, 0, 1)
    check_positive(T, 3, 0)
    print('R(1,0), R(2,0), R(1,1)')
    for r, s in [(1,0), (2,0), (1,1)]:
        v = SCALE*r*(r+10)*evaluate(T, r, s)
        assert v < 0 if not s else v > 0
        print(v)
    print('ad_A^(r-4) E on the original grid: r, L, next coefficient')
    for n in range(4, 13):
        L, next_term = leading(ad(n-4, E))
        assert L and next_term == n*(4*n-2)*L
        print(n, L, next_term)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    main()
