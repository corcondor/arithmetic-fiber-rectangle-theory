"""The five-adic limit, using only Python 3.10+ and ../sixth/lift.py."""
from math import comb
from fractions import Fraction
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'sixth'))
from lift import ordinary, paths


def valuation(n):
    assert n > 0
    a = 0
    while n % 5 == 0:
        n //= 5
        a += 1
    return a


def determinant(kind, p):
    # Evaluate at y=p (a nonnegative integer, not reduced mod 5) and
    # use finite differences below to recover the polynomial over Z.
    size = 10 if kind == 'pair' else 5
    matrix = [[0]*size for _ in range(size)]

    def add(row, col, j, polynomial):
        for i, v in enumerate(polynomial):
            matrix[row+(i+j)%5][col] += v * p**((i+j)//5)

    for j in range(5):
        if kind == 'pair':
            # 2 z^2 s xi' + u^2 xi - s^3 omega
            # 2 z^2 s omega' + u xi - s^2 omega
            add(0, j, j, [1, -6+2*j, 9-2*j])
            add(0, 5+j, j, [-1, 3, -3, 1])
            add(5, j, j, [1, -3])
            add(5, 5+j, j, [-1, 2+2*j, -1-2*j])
        else:
            # s^2 A + 2 z^3 s A'' + 2 z^2 A'
            add(0, j, j, [1, -2+2*j*j, 1-2*j*(j-1)])
    # Sum over permutations via row and column subsets.
    dp = [1]+[0]*((1<<size)-1)
    for mask in range(len(dp)-1):
        row = mask.bit_count()
        for j in range(size):
            if mask >> j & 1:
                continue
            sign = (-1)**((mask >> j).bit_count())
            dp[mask+(1<<j)] += sign * dp[mask] * matrix[row][j]
    return dp[-1]


def matrices():
    for key, bound, target in [('pair',10,[0,2,-6,6,-2]), ('static',5,[1,-2,1])]:
        # Every matrix entry is affine in y. Recover integer coefficients
        # without interpolating a degree-10 polynomial at just 5 field points.
        vals = [determinant(key, i) for i in range(bound+1)]
        out = [Fraction(0)]*(bound+1)
        basis = [Fraction(1)]
        for j in range(bound+1):
            for i,b in enumerate(basis):
                out[i] += b*vals[0]
            vals = [x-y for x,y in zip(vals[1:],vals)]
            basis = [(x-j*y)/(j+1) for x,y in zip([0]+basis,basis+[0])]
        assert all(x.denominator == 1 for x in out)
        got = [int(x)%5 for x in out]
        assert got == [x%5 for x in target]+[0]*(bound+1-len(target))
        print(key, 'determinant coefficients mod 5', got[:len(target)])


def static_power(n, mod):
    # Work in ordinary x, then change coordinate to z=WW'. Arrays start
    # at exponent 0 and are truncated through n except where noted.
    b,cube = ordinary(n+2,mod)
    half = pow(2,-1,mod)
    w = [0,1]
    s = [0,0]
    for j in range(2,n+2):
        s.append(sum(w[i]*w[j-i] for i in range(1,j))%mod)
        w.append(sum(w[j+1-i]*i*(3-2*i)*s[i] for i in range(2,j+1))*half%mod)
    z = [0]+[(i+1)*s[i+1]*half%mod for i in range(1,n+1)]
    assert z[1] == 1
    c = [0]
    for j in range(1,n+1):
        c.append((b[j-1]-2*(j+1)*sum(i*c[i]*cube[j-1-i] for i in range(1,j)))%mod)

    # Recover P(z)=C(X(z)) z X'(z)/X(z) from
    # P(z(x)) = C(x) z(x)/(x z'(x)).
    rhs = [0]
    for j in range(1,n+1):
        a = sum(c[i]*z[j+1-i] for i in range(1,j+1))
        a -= sum(rhs[i]*(j+1-i)*z[j+1-i] for i in range(1,j))
        rhs.append(a%mod)
    out = [0]*(n+1)
    power = z
    for j in range(1,n+1):
        out[j] = rhs[j]
        for i in range(j,n+1):
            rhs[i] = (rhs[i]-out[j]*power[i])%mod
        power = [0]*(j+1)+[sum(power[i]*z[t-i] for i in range(j,t))%mod
                            for t in range(j+1,n+1)]
    assert not any(rhs)
    return out


def constant():
    m = 5
    n = 64*(m-1)+41
    p = static_power(n,5**m)
    # z = T/(1+T), then T = (1-z)^(-1)-1.
    g = [0]+[sum((-1)**(i-j)*comb(i-1,j-1)*p[j] for j in range(1,i+1))%5**m
             for i in range(1,n+1)]
    c = [sum((-1)**(i-l)*comb(i,l)*g[i] for i in range(l,n+1))%5**m
         for l in range(n+1)]
    assert c[0] == c[1] == 0 and sum(c)%5**m == 0
    for t,last in enumerate((6,10,21),1):
        assert max(i for i,x in enumerate(c) if x%5**t) == last
    h = value = Fraction(0)
    for l in range(2,n+1):
        h += Fraction(1,l-1)
        value += 5*h*c[l]
    assert value.denominator%5
    ans = value.numerator*pow(value.denominator,-1,125)%125
    print('coefficients through',n,'last nonzero index mod 5^5',
          max(i for i,x in enumerate(c) if x))
    print('common limit mod 125',ans)
    assert ans == 73
    return ans


def checks(unit):
    targets = [(1,4),(1,5),(1,6),(2,5),(3,4),(3,5),(4,5),(6,4),(7,5)]
    n = max(k*5**a for k,a in targets)
    mod = 5**10
    b,cube = ordinary(n,mod)
    print('k a n carries digits normalized_residue')
    for k,a in targets:
        i = k*5**a
        got = paths(i,mod,b,cube)
        d = comb(3*i,i)
        v = valuation(d)
        assert v == valuation(comb(3*k,k))
        e = a+v-1
        assert valuation(got) == e
        j = 0
        while 5**(j+1)<=k:
            j += 1
        digits = min(3, a-max(4,2*j)-v+1)
        assert 1<=digits<=10-e
        u = (got//5**e)*pow(k*(d//5**v),-1,5**digits)%5**digits
        assert u == unit%5**digits
        print(k,a,i,v,digits,u)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions are required')
    matrices()
    checks(constant())
