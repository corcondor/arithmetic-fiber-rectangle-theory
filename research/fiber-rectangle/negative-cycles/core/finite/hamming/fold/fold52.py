"""Certificate for binary digit sums in five affine families. Python >= 3.10.

Inputs transcribed from corcondor/arithmetic-fiber-rectangle-theory at
55258d92b041d575b64a90161e2deda216f9e792, relative to
research/fiber-rectangle/negative-cycles/core/finite/ :
    sixth/spectrum.txt, seventh/primes.txt, eighth/primes.txt.
The two lists after each prime contain U_p and W_p, respectively (see
eighth/README.md and eighth/method.md). Only their union is used.
By fifth/scalar.md a positive integral zero has residue in {0,-1} U U_p U W_p.
Membership in this sieve is necessary, not sufficient, for a zero.
"""
import argparse
from collections import defaultdict
from functools import lru_cache
from math import isqrt, prod

try:
    from math import sumprod
except ImportError:  # Python 3.10 and 3.11
    from operator import mul

    def sumprod(x, y):
        assert len(x) == len(y)
        return sum(map(mul, x, y))

INPUTS = {
    5: ((), (3,)),
    53: ((23,), ()),
    157: ((), (49, 88, 115)),
    1613: ((148, 674), ()),
    2731: ((835,), (1744,)),
    8191: ((7489,), (6691,)),
    7: ((), (1,)),
    13: ((), (5, 9)),
    79: ((24,), ()),
    313: ((), ()),
    1249: ((1168,), ()),
    3121: ((), (789, 1772, 3020)),
}
BASE = (5, 53, 157, 1613, 2731, 8191)
EXTRA = (7, 13, 79, 313, 1249, 3121)
# (a,b) : (minimum weight at period 52, one witness at period 156).
# The witnesses give upper bounds on the minimum for the modular tests only.
FAMILIES = {
    (1, 0): (13, 22306191045953951743035482794815064402563073),
    (7, 0): (12, 10710498773243488166669104533864480),
    (49, -1): (13, 44612382091907903486070965589630128805126146),
    (49, 13): (10, 47479428515479090745252306788313690334593024),
    (49, 29): (12, 48526421638402617946229853663424215122953928704),
}
PERIOD = 52
Q = (1 << PERIOD) - 1
ALLOWED = {p: sorted({0, p-1, *u, *w}) for p, (u, w) in INPUTS.items()}


def recompute(p):
    """Optional direct check of both root lists, avoiding interpolation.

    See eighth/method.md. The Python implementation takes O(p^3) time
    and O(p) space. Use the cited C++ program for faster large-prime checks.
    """
    inv = [0] + [pow(i, -1, p) for i in range(1, p)]
    w, w2, y, k = ([0]*(p+2) for _ in range(4))
    w[1] = 1
    for n in range(1, p+1):
        if n > 1:
            w[n] = sum(w[n-i]*(1-2*i)*y[i] for i in range(1, n)) % p
        w2[n+1] = sumprod(w[1:n+1], w[n:0:-1]) % p
        y[n] = (n+1)*inv[2]*w2[n+1] % p
        k[n] = sumprod(w[1:n+1], w2[n+1:1:-1]) % p
    b = y
    for _ in range(2):
        deriv = [i*v % p for i, v in enumerate(b)]
        b = [0] + [sumprod(w[1:n+1], deriv[n:0:-1]) % p for n in range(1, p+1)]
    seed = [0] + [b[i]*inv[i+1] % p for i in range(1, p-1)]
    f = [2*i*i*(i+1) % p for i in range(p)]
    initial_zeros, multiplier_zeros = [], []
    for j in range(1, p-1):
        z = [1]
        for d in range(1, p):
            cd = sumprod(z, k[d:0:-1]) % p
            z.append(cd * f[(j-d) % p] * inv[d] % p)
        # The factors j+1 and -4 f(j) are nonzero for 1 <= j <= p-2.
        if sumprod(z[:j], seed[j:0:-1]) % p == 0:
            initial_zeros.append(j)
        if sumprod(z, k[p:0:-1]) % p == 0:
            multiplier_zeros.append(j)
    return tuple(initial_zeros), tuple(multiplier_zeros)


def crt(primes):
    residues, q = [0], 1
    for p in primes:
        inv = pow(q, -1, p)
        residues = [x + q * ((v-x)*inv % p)
                    for x in residues for v in ALLOWED[p]]
        q *= p
    assert len(set(residues)) == len(residues) == prod(len(ALLOWED[p]) for p in primes)
    assert all(0 <= x < q and all(x % p in ALLOWED[p] for p in primes)
               for x in residues)
    return residues, q


def initial():
    assert set(INPUTS) == set(BASE+EXTRA)
    for p in INPUTS:
        assert p >= 5 and all(p % i for i in range(2, isqrt(p)+1))
        assert all(1 <= i <= p-2 for block in INPUTS[p] for i in block)
        assert pow(2, 156, p) == 1
    residues, q = crt(BASE)
    assert 3*q == Q
    return sorted(x+j*q for x in residues for j in range(3))


def folded_classes(a, b, m_classes):
    # A nonempty sum of powers of two reduces to a nonempty one by
    # reducing exponents modulo 52 and cyclically carrying pairs.
    # The final representative is in 1..Q, with residue 0 represented by Q.
    inv = pow(a, -1, Q)
    ts = sorted((m-b)*inv % Q or Q for m in m_classes)
    assert len(set(ts)) == len(ts) == 8640
    assert all(1 <= t <= Q and all((a*t+b) % p in ALLOWED[p] for p in BASE) for t in ts)
    return ts


def uncarries(bits):
    # Inverse cyclic carry. Entries of this tuple are exponents and may repeat.
    for i in set(bits):
        exps = list(bits)
        exps.remove(i)
        j = (i-1) % PERIOD
        yield tuple(sorted(exps+[j, j]))


@lru_cache(maxsize=256)
def lifted(bits):
    # All assignments of each 52-period exponent to a 156-period one.
    sums = [0]
    for i in bits:
        sums = [v+(1 << j) for j in (i, i+52, i+104) for v in sums]
    return sums


def candidates(bits, targets, modulus):
    # Split the exponents in two. For each target residue, the residue
    # of one partial sum determines that of the other modulo 'modulus'.
    half = len(bits)//2
    table = defaultdict(list)
    for x in lifted(bits[half:]):
        table[x % modulus].append(x)
    for y in lifted(bits[:half]):
        rem = y % modulus
        for target in targets:
            for x in table.get((target-rem) % modulus, ()):
                yield x+y


def sieve(a, b, ts, witness):
    assert 1 <= witness < 2**156 and a*witness+b > 0
    assert all((a*witness+b) % p in ALLOWED[p] for p in BASE+EXTRA)
    choices, modulus = crt((313, 1249))
    targets = [(v-b)*pow(a, -1, modulus) % modulus for v in choices]
    level = set()
    # Exhaust every weight *below* the witness. No search through
    # all witnesses at the minimum weight is needed.
    for weight in range(1, witness.bit_count()):
        level = {child for bits in level for child in uncarries(bits)}
        for t in ts:
            if t.bit_count() == weight:
                level.add(tuple(i for i in range(PERIOD) if t >> i & 1))
        if not level:
            continue
        trials = 0
        for bits in sorted(level):
            for t in candidates(bits, targets, modulus):
                trials += 1
                if all((a*t+b) % p in ALLOWED[p] for p in (3121, 79, 13, 7)):
                    raise AssertionError(('smaller weight found', a, b, weight, t))
        print('weight', weight, 'patterns', len(level), 'partial lifts', trials,
              'survivors 0', flush=True)
    print('period 156 minimum binary weight', witness.bit_count(), 'witness', witness)


def main():
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check-primes', nargs='+', type=int, choices=sorted(INPUTS),
                        help='Recompute U_p and W_p directly. Large primes are slow.')
    args = parser.parse_args()
    ms = initial()
    for p in args.check_primes or ():
        result = recompute(p)
        assert result == INPUTS[p], (p, result)
        print('recomputed', p, 'U, W', result, flush=True)
    print('period', PERIOD, 'modulus', Q, 'allowed', len(ms))
    for p in BASE+EXTRA:
        print('prime', p, 'allowed residues', *ALLOWED[p])
    for (a, b), (expected, witness156) in FAMILIES.items():
        ts = folded_classes(a, b, ms)
        witness = min(ts, key=int.bit_count)
        assert witness.bit_count() == expected
        print('family', a, b, 't=0:', 'outside m>0' if b <= 0 else 'excluded')
        assert b <= 0 or b % Q not in ms
        print('period 52 minimum positive t', ts[0], 'minimum binary weight', witness.bit_count(),
              'witness', witness, flush=True)
        sieve(a, b, ts, witness156)


if __name__ == '__main__':
    main()
