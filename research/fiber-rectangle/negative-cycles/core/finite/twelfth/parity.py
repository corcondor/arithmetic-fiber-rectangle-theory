"""Exact integer checks for parity.md. Python 3.10+. Run without -O."""
import os
import sys
import subprocess
from tempfile import TemporaryDirectory
from math import comb, prod, gcd
from pathlib import Path

HERE = Path(__file__).resolve().parent
EIGHTH = HERE.parent / 'eighth'
sys.path.insert(0, str(EIGHTH))
import bounds


def rows(path):
    return [tuple(map(int, l.split())) for l in path.read_text().splitlines()]


def read(full):
    prev = Path.cwd()
    try:
        os.chdir(EIGHTH)
        data = bounds.read()
    finally:
        os.chdir(prev)
    data[14407] = set(), set()  # eleventh/sieve.py full
    used = {p: u for p, (u, w) in data.items() if not w}
    lifts = {}
    for row in rows(EIGHTH / 'digits.txt') + rows(HERE.parent / 'eleventh/nodes.txt'):
        p, r, b = row[:3]
        t = bounds.root(*row)
        assert t is not None and 0 < t < p**b and t % p == r
        assert (p, r) not in lifts
        lifts[p, r] = b, t
    assert set(lifts) == {(p, r) for p, u in used.items() for r in u}
    assert len(used) == 450 and len(lifts) == 445
    print('base primes', len(used), 'simple branches', len(lifts))
    tests = {p: w for p, (u, w) in data.items() if p >= 11 and not u and w
             and len({r % 2 for r in w}) == 1}
    pairs = [(p, r) for p, w in tests.items() for r in sorted(w)]
    tab = rows(HERE / 'second.txt')
    assert [l[:2] for l in tab] == pairs
    if full:
        with TemporaryDirectory() as d:
            exe = Path(d) / 'second'
            subprocess.run([os.environ.get('CXX', 'c++'), '-std=c++17', '-O3', '-march=native',
                            HERE / 'second.cpp', '-o', exe], check=True)
            out = subprocess.check_output([exe], text=True,
                                          input=''.join(f'{p} {r}\n' for p, r in pairs))
            assert out == (HERE / 'second.txt').read_text()
    bad = []
    for p, r, u, v, x, y, d1, d2 in tab:
        assert u == 1 and (v-u) % p == d1 == 0 and (y-x) % p == d2
        if not d2:
            bad.append((p, r))
    assert bad == [(13, 5), (509, 56)]
    print('second discrepancy tests', len(pairs), 'at', len(tests), 'primes; failures', bad)
    products = []
    for e in (0, 1):
        extra = {p for p, w in tests.items() if all(r % 2 == e for r in w)
                 and p not in {x for x, _ in bad}}
        assert not extra.intersection(used) and len(extra) == (105, 98)[e]
        products.append(prod(used)*prod(extra))
        print('parity', e, 'additional primes', len(extra),
              'total', len(used)+len(extra), 'digits in product', len(str(products[-1])))
    return lifts, products


def check(lifts, products, special):
    if special:
        digits, q, a, M = map(int, (HERE/'root.txt').read_text().splitlines()[-1].split()[1::2])
        assert digits == 512 and 0 <= q < 11**digits and q % 11**8 == 73080417
        assert a == 17+22*q and M == 22*11**digits and 0 < a < M and a % 2
        c = list(map(int, (HERE/'exceptional.txt').read_text().split()))
        K, mod, bounds_at = 20, 3, [(1, 819)]
        assert len(c) == 21
    else:
        a, M = 0, 1
        c = [int(x) for i in range(1, 4) for x in (HERE/f'common{i}.txt').read_text().split()]
        K, mod, bounds_at = 30, 11, [(0, 745), (1, 740)]
        assert len(c) == 18
    assert c[-1] and all(sum(v * x**i for i, v in enumerate(c)) % mod for x in range(mod))
    count = 0
    for (p, r), (b, t) in lifts.items():
        y = (t-a)*pow(M, -1, p**b) % p**b
        for j in range(min(len(c), (K+b-1)//b)):
            val = sum(comb(i, j)*c[i]*y**(i-j) for i in range(j, len(c)))
            assert val % (p**(K-j*b)) == 0
            count += 1
    print('exceptional' if special else 'common', 'degree', len(c)-1, 'K', K,
          'no root mod', mod, 'Taylor tests', count)
    for e, E in bounds_at:
        Q = products[e]
        assert gcd(Q, M) == 1
        def upper(T):
            return (T*(T+1))**K * sum(abs(v)*(T//M)**i for i, v in enumerate(c))
        top = upper(10**E)
        assert top < Q**K <= upper(10**(E+1))
        margin = len(str((Q**K-1)//top))-1
        assert top*10**margin < Q**K <= top*10**(margin+1)
        print(f'parity {e} nonzero through 10^{E} with margin > 10^{margin}')


if __name__ == '__main__':
    if not __debug__ or sys.argv[1:] not in ([], ['full']):
        sys.exit('Run python3 -B parity.py [full] with assertions enabled')
    if hasattr(sys, 'set_int_max_str_digits'):
        sys.set_int_max_str_digits(0)
    data = read(bool(sys.argv[1:]))
    for special in (False, True):
        check(*data, special)
