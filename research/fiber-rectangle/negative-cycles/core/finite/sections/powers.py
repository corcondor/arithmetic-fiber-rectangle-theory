"""Exact periods and affine shifts of the normalized bracket at prime powers."""
from collections import Counter
from math import lcm
from states import (apply, certify, det, divide, divmodp, mul, pgcd,
                    Quotient, read, scalar, digits)
from clockwork import project


PERIOD = {
    11: 2,
    13: 42,
    17: 83504,
    19: 6131066257800,
    23: 21914624432020320,
    29: 2316422884629441807872678829233112625671116640,
    31: 129951984779468931799567043419650675520094186091750,
    41: 159198650915910348459971088118448708373944612674343813956024351409459209030770806458807200,
    43: 205998865408035454944943622522842459104498319214674305459207578355509517396423622093325759403027648866441252327023491019065969712124130,
}


def pullback(n, p):
    # [x^k] from the logarithmic differential in T, 1 <= k <= n.
    a, b = [1], [1]
    for i in range(1, n):
        s = -i*(2*i-1)*a[-1] - sum(a[j]*a[i-j] for j in range(1, i))
        a.append(s % p)
        b.append(-sum(a[i-j]*b[j] for j in range(i)) % p)
    k = [1]
    b = mul(b, b, p)[:n]
    ans = []
    for j in range(1, n+1):
        k = mul(k, b, p)[:n]
        ans.append((k+[0]*j)[:j][::-1])
    return ans


def transform(u, p):
    return [sum(t*s for t, s in zip(row, u)) % p
            for row in pullback(len(u), p)]


def roots(h, p):
    g = pgcd(h, [(i*x) % p for i, x in enumerate(h) if i], p)
    r = []
    for a in range(1, p):
        if not divmodp(g, [p-a, 1], p)[1]:
            g = divide(g, [p-a, 1], p)
            r.append(a)
    assert g == [1]
    return r


def half_step(h, rows, D, p):
    # The exact difference, in the original x-coordinate.
    q = Quotient(h, p)
    q.powers(D)
    t = list(digits(q.power(D), q.n))
    t[0] = (t[0]-1) % p
    return transform(apply(rows, t, p), p)


def check(p, heavy=True):
    q, rows = read('phys'+str(p), p)
    jump = next(j for j, x in enumerate(q) if x)
    h, z = q[jump:], rows[jump:]
    n = len(h)-1
    # For p=23 the last pivot is column 27, in one-based numbering.
    cols = list(range(n))
    if p == 23:
        assert n == 26 and not det(z,n,p)
        cols[-1] += 1
    d = det([[row[i] for i in cols] for row in z[:n]], n, p)
    assert d
    sc = scalar(h, z, 0, p)
    u = divide(h, sc, p)
    r = roots(h, p)
    print('p', p, 'start', 1+jump, 'degree', n, 'width', len(z[0]),
          'det', d, 'scalar loss', u, 'double roots', r)
    period = PERIOD[p]
    if heavy:
        certify(h, period, p, [sc])
    print('  least eventual period', period, 'digits', len(str(period)))
    print('  initial S', [row[0]*pow(10, -1, p) % p for row in z[:8]])
    if not r:
        assert period % p
        return
    assert period % p == 0
    D = period//p
    assert D % p
    modes = []
    for root in r:
        a, b = project(h, z, root, p)
        modes.append((root, transform(b, p)))
        assert pow(root, D, p) == 1
        print('  root', root, 'pair', (a[0], b[0]),
              'normalized', (a[0]*pow(10, -1, p) % p, b[0]*pow(10, -1, p) % p))
    v = half_step(h, z, D, p)
    assert v == [sum(t)*D % p for t in zip(*(s for _, s in modes))]
    print('  D mod p', D % p, 'first normalized step', v[0]*pow(10, -1, p) % p)
    blocks = lcm(*(next(i for i in range(1,p) if pow(x, i, p) == 1)
                   for x in r))
    assert D % blocks == 0
    good = [sum(sum(b[k]*pow(e, i, p) for e, b in modes) % p != 0
                for i in range(blocks)) for k in range(len(v))]
    print('  balanced blocks among', blocks, 'first', good[0],
          'counts', sorted(Counter(good).items()))
    print('  partial/exceptions', [(k+1, x) for k, x in enumerate(good)
                                    if x != blocks][:16])
    if p == 41:
        assert D % p == 38 and v[0]*pow(10, -1, p) % p == 8
        assert good[:91] == [blocks]*91 and good[91] == 0
        print('  first 40 normalized differences',
              [x*pow(10, -1, p) % p for x in v[:40]])


if __name__ == '__main__':
    for p in PERIOD:
        check(p)
