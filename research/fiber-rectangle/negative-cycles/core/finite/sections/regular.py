"""The residue quotient and the regular subspace at 41.
All arithmetic uses integers and the Python standard library.
"""
from functools import reduce
from pathlib import Path

from states import (det, divide, divmodp, monic, mul, pgcd, read, trim)


HERE = Path(__file__).resolve().parent
P = 41
X = [0, 1]


def times(f, a):
    return trim([x*a % P for x in f])


def add(f, g):
    return trim([sum(u) % P for u in zip(
        f+[0]*max(0,len(g)-len(f)),g+[0]*max(0,len(f)-len(g)))])


def product(*args):
    return reduce(lambda f, g: mul(f, g, P), args, [1])


def rem(f, g):
    return divmodp(f, g, P)[1]


def power(f, n, g):
    a = [1]
    while n:
        if n & 1:
            a = rem(product(a, f), g)
        f = rem(product(f, f), g)
        n //= 2
    return a


def inverse(f, g):
    a, b = [1], []
    while g:
        q, r = divmodp(f, g, P)
        f, g, a, b = g, r, b, add(a, times(product(q, b), -1))
    assert len(f) == 1
    return times(a, pow(f[0], -1, P))


def der(g):
    return trim([i*c % P for i, c in enumerate(g) if i])


def degrees(f):
    # Degree-d part after removing all smaller-degree irreducibles.
    f = monic(f, P)
    assert pgcd(f, der(f), P) == [1]
    j = 0
    T = X
    parts = []
    while len(f) > 1:
        j += 1
        T = power(T, P, f)
        g = pgcd(add(T, times(X, -1)), f, P)
        if len(g) > 1:
            assert (len(g)-1) % j == 0
            parts.append((j,g))
            f = divide(f, g, P)
    return parts


def normal(f, y):
    n = len(f)-1
    a = y
    m = []
    for i in range(n):
        m.append(a+[0]*(n-len(a)))
        a = power(a, P, f)
    assert a == y
    d = det(m, n, P)
    assert d
    if n == 40:
        # Cartier is inverse Frobenius on the residue.
        u = [sum(x*pow(16, i, P) for i,x in enumerate(row))*
             pow(40, -1, P) % P for row in zip(*m)]
        assert power(u, 40, f) == [18]
    return d


def un(n):
    return [P-1]+[0]*(n-1)+[1]


def quotient():
    s = (HERE/'surface41.txt').read_text(encoding='ascii').splitlines()
    a = [list(map(int,row.split())) for row in s]
    assert len(a) == 142 and all(len(v) == 248 for v in a)
    assert trim(a[0][:]) == [40,1]
    mon = [(i,j,c) for i,row in enumerate(a) for j,c in enumerate(row) if c]
    # At T=0, Y=infinity the edge coordinate is T*Y^41.
    assert min(41*i+1-j for i,j,c in mon) == 0
    face = [a[i][41*i+1] for i in range(7)]
    m = product([11,1],[34,1],[36,1])
    assert face == times(product(m,m),37)
    print('T=0 polar face', face, 'three double roots over F_41')
    # At finite nonzero T, Y=infinity.
    lead = trim([row[-1] for row in a])
    assert lead[:6] == [0]*6
    assert lead[6]
    for t in range(41):
        while len(lead) > 1 and not rem(lead, [(-t) % P, 1]):
            lead = divide(lead, [(-t) % P, 1], P)
    assert len(lead) == 25
    q = divide(lead, pgcd(lead,der(lead),P), P)
    assert len(q) == 3 and [j for j,f in degrees(q)] == [2]
    print('finite Y-poles, remaining quadratic', q)
    # T=infinity. For x=0 the only possible slope is 1.
    assert max(i-j for i,j,c in mon) == 54
    assert all(j+118 >= 2*i for i,j,c in mon)
    assert a[54][0] and a[64][10]
    face = [a[j+54][j] for j in range(11)]
    assert all(i-j < 54 for i,j,c in mon if j > 10)
    b, c = trim([row[0] for row in a]), trim([row[1] for row in a])
    assert len(b) == 55 and b[0]
    got = []
    for g, ordinary in [(b, True), (face,False)]:
        for n,f in degrees(g):
            assert len(f) == n+1
            got.append(n)
            if ordinary:
                y = product(times(add(product(der(b),X), times(c,-1)), 2),
                            inverse(product(der(b), X, X), f))
            else:
                y = times(inverse(X, f), -2)
            d = normal(f, rem(y,f))
            print('  residue', 'finite' if ordinary else 'infinite',
                  'degree', n, 'normal-basis det', d)
    assert got == [1,4,9,40,3,7]
    return divide(product(un(40),un(9),un(7)),product(un(1),un(1)), P)


def regular():
    h, _ = read('phys41', P)
    h = divide(h, X, P)
    d = quotient()
    r = divide(h, d, P)
    assert (len(h)-1,len(d)-1,len(r)-1) == (132,54,78)
    assert pgcd(d, r, P) == [25,1]
    assert pgcd(r, der(r), P) == [1]
    print('order', len(h)-1, 'residues', len(d)-1, 'regular', len(r)-1)
    print('regular polynomial, increasing coefficients', r)
    print('factors by degree and count', [(i, (len(f)-1)//i) for i,f in degrees(r)])
    print('shared factor', pgcd(d,r,P))
    return r


if __name__ == '__main__':
    regular()
