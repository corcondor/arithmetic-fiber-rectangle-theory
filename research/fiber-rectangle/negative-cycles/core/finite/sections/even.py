"""Exact least periods on the even structural layers.
In the first family the step in the section number is two.
"""

from states import apply, certify, divide, mul, read, scalar
from structural import DATA


def decimate(p):
    g, m = read(f'test{p}t0', p)
    h = divide(g, [0, p-1, 1], p)
    if p == 43:
        h = divide(h, [1,0,0,0,1], p)
    z = [(v[0]-u[0]) % p for u, v in zip(m[1:], m[2:])]
    n = len(h)-1
    assert len(z) >= n
    while len(z) < 2*n:
        z.append(-sum(x*y for x, y in zip(z[-n:], h)) % p)
    a = [(-x if (n-i) % 2 else x) % p for i, x in enumerate(h)]
    f = mul(a, h, p)
    assert not any(f[1::2])
    d = scalar(f[::2], [[u] for u in z[::2]], 0, p)
    assert DATA[p, 0] % 2 == 0
    period = DATA[p,0]//2
    certify(d, period, p)
    print('p', p, 'even order', len(d)-1, 'first period', period)


if __name__ == '__main__':
    for p in (31, 41, 43):
        decimate(p)
