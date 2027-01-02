"""Determine every even d >= 2 for which a fixed marked family has L=0.

Run in this directory with Python 3.10+. Examples:
    python -B classify.py 2 2
    python -B classify.py 2 4 6
    python -B classify.py --examples

Python: classify({(2,4):1, (4,2):-1}) returns (roots, cutoff, polynomials).
roots=None means all positive even d. Otherwise roots is an exhaustive tuple.
polynomials[(i,j)] is the coefficient of i^d d^j, zero if the key is absent.
Coefficients of input words should be integers (clear common denominators).
"""
from collections import Counter
from functools import cache
from sys import argv
from verify import q


@cache
def splits(seq):
    """Ordered bipartitions of positions, grouped by output sequence pair."""
    if not seq:
        return (((), (), 1),)
    out = Counter()
    for j, k, n in splits(seq[:-1]):
        out[j+seq[-1:], k] += n
        out[j, k+seq[-1:]] += n
    return tuple((j, k, n) for (j, k), n in out.items())


@cache
def leading(seq):
    if not seq:
        return 1
    a = seq[-1]
    total = 0
    for j, k, n in splits(seq[:-1]):
        i, l = len(j)+1, len(k)+1
        total += (n*leading(j)*leading(k)
                  * ((i**a-l**a)*(i*q(k)-l*q(j))-a*(l*i**a+i*l**a)))
    return total


@cache
def terms(seq, word):
    if not word:
        return {(len(seq)+1, 0): leading(seq)}
    a, v = word[0], word[1:]
    out = Counter(terms(seq+(a,), v))
    for j, k, n in splits(seq):
        i, l = len(j)+len(v)+1, len(k)+1
        scale = 2*n*leading(k)
        gap = (i+l)**a-l**a
        c0 = scale*((l*(q(j)+q(v))-i*q(k))*gap+a*i*l**a)
        c1 = scale*l*gap
        for (base, power), coef in terms(j, v).items():
            out[base, power] += coef*c0
            out[base, power+1] += coef*c1
    return {key: coef for key, coef in out.items() if coef}


def classify(words):
    if not words or len({(len(w), sum(w)) for w in words}) != 1:
        raise ValueError('Give a nonempty linear combination in a single bidegree.')
    if not all(type(a) is int and a > 0 and a % 2 == 0 for w in words for a in w):
        raise ValueError('Outer exponents must be positive even integers.')
    if not all(type(c) is int for c in words.values()):
        raise ValueError('Clear denominators before calling classify.')
    length = len(next(iter(words)))
    acc = Counter()
    for w, mult in words.items():
        for key, coef in terms((), w).items():
            acc[key] += mult*coef
    p = {key: coef for key, coef in acc.items() if coef}
    if not p:
        return None, None, {}
    k, r = max(p)
    c = abs(p[k, r])
    C = sum(abs(v) for (i, j), v in p.items() if i == k and j < r)
    B = sum(abs(v) for (i, j), v in p.items() if i < k)
    if k == 1:
        # Cauchy polynomial root bound. Integral division rounds down.
        D = 2+C//c
    else:
        D = max(1, k*length, (2*C+c-1)//c)
        while 2*B*D**length*(k-1)**D >= c*k**D:
            D *= 2
    roots = tuple(d for d in range(2, D, 2)
                  if not sum(v*i**d*d**j for (i, j), v in p.items()))
    return roots, D, p


def examples():
    from verify import evaluate
    for word in ((2,), (2, 2), (2, 4, 6), (6, 2, 4, 2), (2,)*9):
        roots, D, p = classify({word: 1})
        assert roots is not None and word[-1] in roots
        for d in range(0, 16, 2):
            assert evaluate(word, d) == sum(v*i**d*d**j for (i, j), v in p.items())
        print('word', word, 'roots', roots, 'cutoff', D)
    u = (-8, 25, -26, 0, 26, -25, 8)
    v = (1604183261625, 5226953161342, 1228595702550,
         -98460466892907, 94717239965825, -23895243950616, 0)
    for coeffs in (u, v):
        family = {(a, 16-a): c for a, c in zip(range(2, 16, 2), coeffs)}
        assert classify(family) == (None, None, {})
    print('Both w=16 directions vanish for every positive even d.')


if __name__ == '__main__':
    if argv[1:] == ['--examples']:
        examples()
    else:
        roots, D, p = classify({tuple(map(int, argv[1:])): 1})
        print('coefficient of i^d d^j, by (i,j):', dict(sorted(p.items())))
        print('cutoff:', D)
        print('all positive even roots:', roots)
