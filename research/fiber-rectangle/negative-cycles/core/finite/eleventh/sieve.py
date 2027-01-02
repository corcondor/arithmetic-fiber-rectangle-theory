"""Check the auxiliary polynomial. Python 3.10+, standard library."""
import os
import sys
import subprocess
from tempfile import TemporaryDirectory
from math import comb, isqrt, prod
from pathlib import Path
from collections import Counter

HERE = Path(__file__).resolve().parent
EIGHTH = HERE.parent / 'eighth'
sys.path.insert(0, str(EIGHTH))
import bounds  # from finite/eighth

K = 20
LIMIT = 581
BONUS = 14407


def regenerate(extra):
    """Regenerate the extra data only. See sieve.md for the inherited data."""
    cxx = os.environ.get('CXX', 'c++')
    with TemporaryDirectory() as d:
        exe = Path(d) / 'digits'
        subprocess.run([cxx, '-std=c++17', '-O3', EIGHTH / 'digits.cpp',
                        '-o', exe, '-lgmpxx', '-lgmp'], check=True)
        for row in extra:
            data = subprocess.check_output([exe, *map(str, row[:3])], text=True)
            assert tuple(map(int, data.split())) == row
        exe = Path(d) / 'exact'
        subprocess.run([cxx, '-std=c++17', '-O3', '-march=native', EIGHTH / 'exact.cpp',
                        '-o', exe], check=True)
        data = subprocess.check_output([exe, str(BONUS), str(BONUS)], text=True)
        assert data.split() == '14407 9671 9605 6479 |'.split()


def read_rows(path):
    return [tuple(map(int, line.split())) for line in path.read_text().splitlines()]


def main():
    if not __debug__ or sys.argv[1:] not in ([], ['full']):
        sys.exit('Run python3 -B sieve.py [full] with assertions enabled')
    if hasattr(sys, 'set_int_max_str_digits'):
        sys.set_int_max_str_digits(0)
    prev = Path.cwd()
    try:
        os.chdir(EIGHTH)
        data = bounds.read()
    finally:
        os.chdir(prev)
    assert all(BONUS % i for i in range(2, isqrt(BONUS) + 1)) and BONUS not in data
    data[BONUS] = set(), set()  # finite/ninth, independently checked in full mode
    used = {p: u for p, (u, w) in data.items() if not w}
    old = read_rows(EIGHTH / 'digits.txt')
    extra = read_rows(HERE / 'nodes.txt')
    assert [row[:3] for row in old] == bounds.required(data)
    expected = [(p, r, 7 if p < 1800 else 5) for p, u in used.items()
                if not (p >= 157 and len(u) == 1) for r in sorted(u)]
    assert [row[:3] for row in extra] == expected
    if sys.argv[1:]:
        regenerate(extra)

    c = list(map(int, (HERE / 'witness.txt').read_text().splitlines()))
    assert len(c) == 15 and c[-1]
    count = 0
    branches = {}
    for row in old + extra:
        p, r, b = row[:3]
        a = bounds.root(*row)
        assert a is not None and 0 < a < p**b and a % p == r
        assert (p, r) not in branches
        branches[p, r] = b
        for j in range(min(len(c), (K + b - 1) // b)):
            mod = p ** (K - b*j)
            val = sum(comb(i, j) * c[i] * a**(i-j) for i in range(j, len(c)))
            assert val % mod == 0
            count += 1
    assert set(branches) == {(p, r) for p, u in used.items() for r in u}
    assert all(len({branches[p, r] for r in u}) <= 1 for p, u in used.items())
    print('primes', len(used), 'by number of initial roots',
          sorted(Counter(map(len, used.values())).items()))
    print('simple branches', len(branches), 'inherited', len(old), 'new', len(extra))
    print('Taylor congruences', count)
    for b in range(2, 4001):
        if all(sum(v * x**i for i, v in enumerate(c)) % b for x in range(b)):
            break
    else:
        raise ValueError('No root obstruction found')
    print('no integer root by reduction modulo', b)

    Q = prod(used)
    T = 10**LIMIT
    norm = sum(abs(v) * T**i for i, v in enumerate(c))
    upper = (T*(T+1))**K * norm
    assert upper < Q**K
    margin = len(str((Q**K - 1) // upper)) - 1
    assert 10**margin * upper < Q**K <= 10**(margin + 1) * upper
    print('decimal digits of Q, norm, upper, Q^K', *(len(str(v)) for v in (Q, norm, upper, Q**K)))
    print('Q^K / upper > 10^' + str(margin))
    print('no positive integer zero through 10^' + str(LIMIT))

    # Each nonstructural prime can occur for at most len(U_p) zeros in total.
    for e in (600, 650, 700, 750, 780, 789):
        x = 10**e
        q, d = Q, 0
        for p in sorted(used, reverse=True):
            if q <= x*(x+1):
                break
            d += 1
            q //= p
        assert d > 0 and q <= x*(x+1)
        print('through 10^' + str(e), 'primes missed at least', d,
              'zeros at most', len(branches)//d)

    # Vandermonde obstruction for intervals anywhere on the positive axis.
    for s in (3, 6, 10, 11, 12, 20):
        lower = prod(p ** (max(0, s - len(u) - 1)**2 // 4) for p, u in used.items())
        pairs = comb(s, 2)
        e = (len(str(lower)) - 1) // pairs
        assert 10**(e*pairs) < lower <= 10**((e+1)*pairs)
        print('at most', s-1, 'zeros in any interval of length 10^' + str(e))


if __name__ == '__main__':
    main()
