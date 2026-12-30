"""Find a nonzero motivic pairing for a requested order and row count.

python -B detect.py             # proof seeds and examples
python -B detect.py 13 58       # one full evaluation
Every output is a Lie pairing in a quotient, not a floating point period.
"""
from fractions import Fraction
from math import comb, factorial
from pathlib import Path
import sys
from grid import SCALE, evaluate


def cuts(nmax, p):
    """L for ad_A^(n-1) sigma_(p+1). See fourth/intervals.md."""
    assert nmax >= 1 and p >= 2 and p % 2 == 0
    g = [0, 1]
    for n in range(2, nmax+1):
        g.append(-2*n*sum(comb(n-2,j-1)*g[j]*g[n-j] *
                          (j*(n-j)+2*(n-2*j)**2) for j in range(1,n)))
        assert g[n]*(-1)**(n-1) > 0
    h = [0]+[g[i]*i**p for i in range(1, nmax+1)]
    for k in range(1, nmax+1):
        yield h[k]
        # Descend to keep the right hand side at level k.
        for n in range(nmax, k, -1):
            for j in range(1, n-k+1):
                m = n-j
                factor = 4*m*(2*n*n-j*j)+2*(p-4)*j*(n*n-j*j)
                h[n] += comb(n-k-1,j-1)*factor*h[m]*g[j]


def seeds():
    # p = 2s+2. For p >= 72 the tail estimate in support.pdf applies.
    for n in range(1,10):
        assert 8*(16+4*72)*8**72 < 9**72
        assert (16+4*73)*8 < (16+4*72)*9
        opposite = []
        for p in range(4,72,2):
            v = list(cuts(n,p))[-1]
            assert v != 0, (n, p)
            if v*(-1)**(n-1) < 0:
                opposite.append(p)
        print('seed', n, 'exceptions to eventual sign', opposite)
    print('9 x 34 exact nonzero tests and the p >= 72 inequality')


def tables():
    # grid.txt is the small certificate rebuilt by grid.py.
    rows = Path(__file__).with_name('grid.txt').read_text(encoding='utf8').splitlines()
    T = []
    for j in range(9):
        k, *c = map(int, rows[j+2].split())
        assert k == j and len(c) == 17-j
        T.append(c)
    exceptional = {int(row.split()[0]): int(row.split()[1]) for row in rows[-9:]}
    assert set(exceptional) == set(range(4,13)) and all(exceptional.values())
    return T, exceptional


def witness(r, h, tables):
    if not (1 <= r and h % 2 == 0 and h >= 4*r):
        raise ValueError('Scope: r >= 1 and even h >= 4r')
    s = (h-4*r)//2
    T, exceptional = tables
    if s or r == 1:
        n = 1+(r-1)%9
        p = 2*s+2
        label = 'ad_A^%d sigma_%d' % (n-1, p+1)
        L = list(cuts(n,p))[-1]
    elif r >= 4:
        n = 4+(r-4)%9
        label = 'ad_A^%d E' % (n-4)
        L = exceptional[n]
    else:
        raise ValueError('Depths 2 and 3 are zero at h=4r')
    if n != r:
        label = 'ad_C^%d (%s)' % ((r-n)//9, label)
    for m in range(n, r, 9):
        R = SCALE*m*(m+10)*evaluate(T, m, s)
        assert R > 0
        L *= 2*(4*m+2*s-2)*R
    assert L != 0
    pairing = Fraction(-2*factorial(r)*(h-2)*L, r+1)
    pairing *= Fraction((-1)**(h//2)*2*h, factorial(h//2-1))
    return label, L, pairing


def main():
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    tab = tables()
    if len(sys.argv) == 3:
        r, h = map(int, sys.argv[1:])
        label, L, pairing = witness(r,h,tab)
        print('r, h, w:', r,h,h-r)
        print(label)
        print('L =', L)
        print('graph pairing =', pairing)
        return
    if len(sys.argv) != 1:
        raise SystemExit('Usage: python -B detect.py [r h]')
    seeds()
    assert witness(4,16,tab)[2] == Fraction(352256,15)
    assert witness(3,14,tab)[2] == Fraction(12096,5)
    print('r h w | primitive | L | graph pairing')
    for r,h in [(1,4), (2,10), (3,14), (1,16), (2,16), (3,16), (4,16),
                (10,42), (11,48), (13,52), (13,58)]:
        label, L, pairing = witness(r,h,tab)
        print(r,h,h-r, '|', label,'|',L,'|',pairing)
    count = 0
    for r in range(1,257):
        for s in (0,1,2,3,17,35,102):
            if not s and r in (2,3):
                continue
            assert witness(r,4*r+2*s,tab)[2]
            count += 1
    print('nonzero rational tests', count)


if __name__ == '__main__':
    main()
