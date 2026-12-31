"""Check the pole coefficients, energy residues and the short path over Q.
Coefficients in the path are polynomials in z. All output is exact.
"""
from fractions import Fraction as Q


def add(*terms):
    y = {}
    for v in terms:
        if not isinstance(v, dict):
            v = {0: v}
        for k, a in v.items():
            y[k] = y.get(k, 0)+a
    return {k: v for k, v in y.items() if v}


def times(*terms):
    x = {0: Q(1)}
    for v in terms:
        if not isinstance(v, dict):
            v = {0: v}
        x = add(*({i+j: a*b} for i, a in x.items() for j, b in v.items()))
    return x


def diff(x):
    return {j-1: j*a for j, a in x.items() if j}


def ordered(x):
    return ' '.join(f'{k}={x[k]}' for k in sorted(x))


def poles():
    # A_j is a polynomial in alpha^2.
    x = {1: 1}
    c = [{0: -3}]
    for j in range(1, 7):
        r = add(*(times(2, c[i], c[j-i]) for i in range(1, j)),
                *(times(2, c[i], c[j-1-i]) for i in range(j)))
        if j >= 2:
            r = add(r, times(-2, x, c[j-2]))
        if j < 6:
            c.append(times(-Q(1, (j-6)*(j+1)), r))
    assert c[1] == {0: Q(9, 5)}
    assert r == times(-Q(3, 3125), {0: 14553, 1: -9375, 2: 1250})
    assert (1250*198**2-9375*198*25+14553*25**2) % 67
    assert (9375*198-14553*25) % 109
    print('pole obstruction', ordered(r))


def residue():
    a = {-2: -3, 0: Q(1, 2), 2: -Q(1, 20)}
    b, v = times(a, a), {1: -3}
    t = {1: 1}
    j = (add(b, times(Q(7, 6), a, b)))[-2]
    h = [times(3, t, b), times(-4, b, v),
         times(-2, t, add(a, -1), diff(times(a, v))),
         times(-1, t, add(times(3, a), 1), a, diff(v))]
    u = [y[-1] for y in h]
    assert j == -Q(36, 5)
    assert u == [-9, -36, -18, -36]
    assert (-5*j+u[0]+u[3], u[1]+u[2]) == (-9, -54)
    print('J(A)/q', j, 'H', *(str(w) for w in u), 'total -9 -54r')


def short():
    b, c = {2: -Q(1, 3), 4: Q(1, 90)}, {2: Q(2, 3), 4: -Q(1, 15)}
    v = {1: -12, 3: 2, 5: -Q(1, 5)}
    f = [{0: 1}]
    for j in range(1, 6):
        r = add(*(times(fn, add(i*(i-1)*b.get(j-i, 0)+i*c.get(j-i, 0),
                                {1: v.get(j-i, 0)}))
                  for i, fn in enumerate(f)))
        if j < 5:
            f.append(times(-Q(1, j*j*(j-5)), r))
    assert f[4] == {2: -Q(1, 4), 4: Q(3, 2)}
    assert r == {3: 9, 5: -18}
    print('short', ordered(r))


if __name__ == '__main__':
    poles()
    short()
    residue()
