"""Autonomous checks at the pole. All operations are in the prime field.
h is the constant term of the cubic for X, g is its half-linear term.
"""
from math import comb


def coefficient(p, j, g, h):
    d = (p-1)//2
    return sum(comb(d, i)*comb(d-i, j-3*i)*pow(4, i, p)
               * pow(2*g, j-3*i, p)*pow(h, d+2*i-j, p)
               for i in range(j//3+1) if j-3*i <= d-i) % p


def series(p, g, h):
    # t^2 X at the pole, keeping the residual at the second resonance
    # and choosing the free coefficient at p-1 to be zero.
    u = [1]
    for j in range(1, p+4):
        R = (6*sum(u[i]*u[j-i] for i in range(1, j))+(j == 4)*g) % p
        if j == 6:
            assert R == 0
            u.append(-h*pow(28, -1, p) % p)
        elif j == p-1:
            if R:
                return None
            u.append(0)
        else:
            u.append(R*pow((j-6)*(j+1), -1, p) % p)
    return u


def div(n, a, b, p):
    v, inv = [], pow(b[0], -1, p)
    for j in range(n):
        v.append((a[j]-sum(v[i]*b[j-i] for i in range(j)))*inv % p)
    return v


def paths(p, x):
    # g = -1/6, u = t^2 a. The short path is tested at all z in F_p.
    u = [-3*c % p for c in x]
    u[2] = (u[2]+pow(2, -1, p)) % p
    b = div(p, [(i-2)*c for i, c in enumerate(u)], u, p)
    c = [(2*(j == 2)-sum(b[i]*b[j-i] for i in range(j+1))) % p
         for j in range(p)]
    assert (b[0], c[0]) == (p-2, p-4)

    def path(start, end, z):
        a = {start: 1}
        for j in range(start+1, end+1):
            h = sum(y*(b[j-i]*i*(i-1)+c[j-i]*i+4*z*u[j-i-1])
                    for i, y in a.items()) % p
            if j == end:
                return h
            a[j] = -h*pow(j*j*(j-5), -1, p) % p

    for z in range(p):
        assert path(0, 5, z) == (9*z**3-18*z**5) % p
    long = path(5, p, 0)
    assert long
    # Coefficient of t^(p-1) in (a-1)^(-2).
    u[2] = (u[2]-1) % p
    inv = div(p-4, [1]+[0]*p, u, p)
    top = sum(a*b for a, b in zip(inv, reversed(inv))) % p
    return long, top


def dual(p):
    # X'' = 6X^2 + epsilon at h = 1 over F_p[epsilon]/epsilon^2.
    u, v = [1], [0]
    for j in range(1, p):
        a = 6*sum(u[i]*u[j-i] for i in range(1, j)) % p
        b = (12*sum(u[i]*v[j-i] for i in range(1, j))+(j == 4)) % p
        if j == 6:
            assert not a and not b
            u.append(-pow(28, -1, p) % p)
            v.append(0)
        elif j == p-1:
            assert not a and b
            return -b % p
        else:
            t = pow((j-6)*(j+1), -1, p)
            u.append(a*t % p)
            v.append(b*t % p)


def run(p):
    g = -pow(6, -1, p) % p
    count, sample = 0, '-'
    for h in range(p):
        u = series(p, g, h)
        assert (u is None) == bool(coefficient(p, p-1, g, h))
        if u is None:
            continue
        pivot = coefficient(p, p-2, g, h)
        assert pivot == u[p+1] != 0
        long, top = paths(p, u)
        x1 = -pow(6, -1, p) % p
        P1 = 9*(4*x1**3+2*g*x1+h)
        assert P1*top % p == 2*pivot % p
        count += 1
        if count == 1:
            sample = f'({h},{pivot},{top},{long})'
    deriv = dual(p) if p % 6 == 5 else '-'
    print(f'{p:3}    {count:2}     {sample:20}    {deriv}')


if __name__ == '__main__':
    print('  p   #h     first (h,c,top,long)    dual')
    for p in range(13, 132, 2):
        if all(p % j for j in range(3, int(p**0.5)+1, 2)):
            run(p)
