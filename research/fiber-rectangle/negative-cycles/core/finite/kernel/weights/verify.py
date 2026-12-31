"""Exact checks of the marked depth-one bracket identities. Python >=3.10."""
from functools import cache
from itertools import product, permutations
from math import comb, prod


def split(seq):
    for flags in product((0, 1), repeat=len(seq)):
        yield (tuple(x for x, b in zip(seq, flags) if b),
               tuple(x for x, b in zip(seq, flags) if not b))


def q(seq):
    return sum(seq) + 2*len(seq)


@cache
def g(seq):
    if not seq:
        return 1
    a = seq[-1]
    total = 0
    for j, k in split(seq[:-1]):
        i, l = len(j)+1, len(k)+1
        total += ((i**a-l**a)*(i*q(k)-l*q(j))-a*(l*i**a+i*l**a))*g(j)*g(k)
    return total


@cache
def h(seq, word, d):
    if not word:
        return (len(seq)+1)**d*g(seq)
    a, v = word[0], word[1:]
    total = h(seq+(a,), v, d)
    for j, k in split(seq):
        i, l = len(j)+len(v)+1, len(k)+1
        t = 2*((l*(d+q(j)+q(v))-i*q(k))*((i+l)**a-l**a)+a*i*l**a)
        total += t*h(j, v, d)*g(k)
    return total


def evaluate(word, d):
    return h((), word, d)


def direct(word, d):
    """Independently evaluate the full coordinate polynomial on the grid.
    The factorial labels for vertices are not used. Tuples represent polynomials
    in lambda modulo lambda^m. No leading-coefficient simplification is applied.
    """
    m = len(word)+1
    y = [tuple(comb(2*k, k)//(k+1)*i**(k+1) for k in range(m)) for i in range(m+1)]

    def minus(a, b):
        return tuple(u-v for u, v in zip(a, b))

    def add(a, b):
        return tuple(u+v for u, v in zip(a, b))

    def mul(a, b):
        return tuple(sum(a[j]*b[k-j] for j in range(k+1)) for k in range(m))

    @cache
    def gap(i, j, a):
        if a == 0:
            return (1,)+(0,)*(m-1)
        return mul(gap(i, j, a-1), minus(y[j], y[i]))

    @cache
    def coord(w, labels):
        if not w:
            return gap(labels[0], labels[1], d)
        a, v = w[0], w[1:]
        out = (0,)*m
        # D_a C_v inserts one vertex in any gap.
        for r in range(1, len(labels)-1):
            diff = minus(gap(labels[r-1], labels[r], a),
                         gap(labels[r], labels[r+1], a))
            out = add(out, mul(diff, coord(v, labels[:r]+labels[r+1:])))
        full = gap(labels[0], labels[-1], a)
        right = minus(gap(labels[-2], labels[-1], a), full)
        left = minus(full, gap(labels[0], labels[1], a))
        return add(out, add(mul(coord(v, labels[:-1]), right),
                            mul(coord(v, labels[1:]), left)))
    ans = coord(word, tuple(range(m+1)))
    assert not any(ans[:-1])
    return ans[-1]


def col(a, b):
    def p1(x):
        return (-a*((2*x-a-2)*(3**b-2**b)+b*2**b)
                + ((x+b+2)*(3**a-1)+2*a)*(x*(2**b-1)+b))

    def p2(x):
        return -a*((x+a+2)*(3**b-1)+2*b)-b*((x+b+2)*(3**a-1)+2*a)

    p3 = a*((2**b-1)*(a+2)+b*(2**b+2))
    return (p1(0), (p1(1)-p1(-1))//2, (p1(1)+p1(-1))//2-p1(0),
            p2(0), p2(1)-p2(0), p3)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def det(matrix):
    n = len(matrix)
    return sum((-1)**sum(x>y for j, x in enumerate(p) for y in p[j+1:])
               * prod(matrix[i][p[i]] for i in range(n))
               for p in permutations(range(n)))


def tables(s, t):
    first = (t*t+6*t+8
             - 3**s*(9*s*s+36*s*t+90*s+9*t*t+126*t+216)
             + 2**s*(4*s*t-8*s-4*t*t-16*t-48)
             + 6**s*(72*s*s+108*s*t+576*s+36*t*t+432*t+1152)
             - 6**s*2**t*(576*s*s+288*s*t+3456*s+576*t+4608)
             + 2**(s+t)*(32*s*t+128*s+64*t+256)
             + 6**s*3**t*(648*s*s+3240*s+3888)
             + 3**(s+t)*(81*s*s+162*s))
    second = (t*t+2*t
              + 3**s*(9*s*s+18*s*t+54*s+9*t*t+54*t+72)
              - 6**s*3**t*(1296*s*s+1944*s*t+10368*s+648*t*t+7776*t+20736)
              - 2**(s+t)*(16*s*t+96*s+32*t*t+192*t+384)
              - 2**s*(8*s*t+8*t*t+32*t)
              + 3**(s+t)*(-81*s*s+162*s*t+162*s+162*t*t+1296*t+1944)
              + 6**s*2**t*(288*s*s+576*s*t+2592*s+288*t*t+2592*t+5760)
              + 6**(s+t)*(2592*s*s+1296*s*t+15552*s+2592*t+20736))
    return first, second


def run():
    cases = 0
    for length in range(5):
        for word in product((2, 4, 6), repeat=length):
            for d in (0, 2, 4, 6, 8):
                assert evaluate(word, d) == direct(word, d)
                cases += 1
    print('Direct grid checks:', cases)
    original = [evaluate((2,)*j, 4) for j in range(7)]
    assert original[:5] == [1, -36, 1728, 144000, 35500032]
    print('Original:', original)
    for a, b, d in product(range(2, 15, 2), range(2, 15, 2), range(0, 14, 2)):
        v = (1, d, d*d, 2**d, d*2**d, 3**d)
        assert evaluate((a, b), d) == 4*dot(col(a, b), v)
    A = range(2, 16, 2)
    u = (-8, 25, -26, 0, 26, -25, 8)
    v = (1604183261625, 5226953161342, 1228595702550,
         -98460466892907, 94717239965825, -23895243950616, 0)
    matrix = list(zip(*(col(a, 16-a) for a in A)))
    minor = det([row[:5] for row in matrix[1:]])
    assert minor % 7 == 4
    assert all(dot(row, u) == dot(row, v) == 0 for row in matrix)
    print('Nonzero minor mod 7:', minor % 7)
    # Depth-two polynomial evaluated at (1,t) has degree <=16.
    for t in range(17):
        assert sum(c*(t**b*(1-(t-1)**a) + (t-1)**a-t**a
                      + (t-1)**b*(t**a-1))
                   for a, c in zip(A, u) for b in [16-a]) == 0
    coeff = [sum(c*(3**a-1)*fn(16-a) for a, c in zip(A, v))
             for fn in (lambda b: 2**b-3**b, lambda b: 3**b-1, lambda b: 1-2**b)]
    assert coeff == [844994142085201920000, -844994142085201920000, 0]
    print('Polynomial witness coefficients on bases 1,2,3:', coeff)
    # Each table difference has bases among 1,2,3,6 and degree <=2
    # in each variable. Twelve consecutive points suffice per variable.
    for s, t in product(range(12), repeat=2):
        for r, (a, d) in zip(tables(s, t), ((s+2, s+t+4), (s+t+4, s+2))):
            assert 4*r == evaluate((a, a), d) and r > 0
    print('Both depth-three tables: OK')


if __name__ == '__main__':
    run()
