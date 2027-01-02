"""Finite Laurent checks for branch.md. Python 3.10+, standard library.

The static series is built in x and pulled back by x=z-z^2. All checks
here are independent of the Laurent fixed point implementation in laurent.py.
"""
from math import comb, factorial
from collections import defaultdict

MOD = 1 << 12
OUT = 1 << 8


def val(n):
    assert n
    return (n & -n).bit_length() - 1


def clean(p, q=MOD):
    return {i: c % q for i, c in p.items() if c % q}


def add(*terms):
    out = defaultdict(int)
    for scalar, p in terms:
        for i, c in p.items():
            out[i] += scalar*c
    return clean(out)


def mul(*polys):
    out = {0: 1}
    for p in polys:
        new = defaultdict(int)
        for i, c in out.items():
            for j, d in p.items():
                new[i+j] += c*d
        out = clean(new)
    return out


ONE = {0: 1}
Z = {0: 1, 1: -1}                # 1-y
JAC = {1: 2, 0: -1}              # 1-2z
INV = {i: -(2**i) for i in range(12)}
assert mul(JAC, INV) == ONE


def dz(p):
    return clean({i-1: -i*c for i, c in p.items() if i})


def D(p):
    return mul({1: 1, 2: -1}, INV, dz(p))


def static():
    # At precision 2^12 degree <= 1+5*11 in z.
    N = 56
    w = [0]*(N+1)
    v = [0]*(N+1)
    w[1] = 1
    for n in range(1, N+1):
        if n > 1:
            w[n] = sum(w[n-j]*(1-2*j)*v[j] for j in range(1, n)) % MOD
        v[n] = sum(i*w[i]*w[n+1-i] for i in range(1, n+1)) % MOD

    def T(a):
        return [sum(i*a[i]*w[n+1-i] for i in range(1, n+1)) % MOD
                for n in range(N+1)]

    def pull(a):
        return [sum(a[n-j]*(-1)**j*comb(n-j, j) for j in range(n//2+1)) % MOD
                for n in range(N+1)]

    fz = pull(T(T(v)))
    assert fz[1] == 1
    for k in range(2, N+1):
        assert fz[k] % (2 << k.bit_count()) == 0
    print("Seed  f(z(1-z)): strict coefficient bound PASS")
    wz = pull(w)
    w_y = clean({j: (-1)**j*sum(wz[k+1]*comb(k, j) for k in range(j, N))
                 for j in range(N)})
    W = mul(Z, w_y)
    V = mul(W, INV, dz(W))
    assert w_y == add((1,{1:1}), (1,mul(w_y,V)),
                      (-2,mul({1:1},W,INV,dz(V))))
    return mul(w_y, w_y, w_y, {-2: 1})


def solve_G(m, poly):
    K = mul(Z, poly)
    F = 2*m*m*(m+1)

    def step(g):
        U = mul(K,g)
        h = add((1, D(U)), (F, mul(U,U)))
        return add((1, ONE), (-2*(3*m*m+2*m), U),
                   (2*(3*m+1), h), (-2, D(h)), (-2*F, mul(U,h)))

    G = ONE
    for _ in range(12):
        G = step(G)
    assert step(G) == G
    return mul(K, G), add((-1, mul(JAC, poly, G)))


def exp_factor(H, m):
    F = 2*m*m*(m+1)
    J = {}
    for i, c in H.items():
        if i:
            d = i & -i
            assert d <= 32 and (F*c) % d == 0
            J[i] = (F*c//d)*pow(i//d, -1, OUT) % OUT
    J[0] = -sum(J.values())
    J = clean(J, OUT)
    lift = ONE
    if m % 4 == 1:
        q = {-2: 1, 0: -1}
        lift = add((1, ONE), (2, q))
        power = ONE
        for i in range(1, 16):
            power = mul(power, q)
            d = i & -i
            J = add((1,J), (((-2)**i//d)*pow(i//d, -1, OUT), power))
    assert all(c % 4 == 0 for c in J.values())
    j = {i: c//4 for i,c in J.items()}
    result = ONE
    power = ONE
    for h in range(1, 7):
        power = mul(power, j)
        u = factorial(h)
        d = u & -u
        result = add((1,result), ((4**h//d)*pow(u//d, -1,OUT), power))
    return clean(mul(lift, result), OUT)


def check():
    poly = static()
    minima = {}
    for m in range(256):
        F = 2*m*m*(m+1)
        U, H = solve_G(m, poly)
        expFI = exp_factor(H,m)
        mult = add((1, ONE), (2*(m+1), D(U)),
                   (2*(m+1)*F, mul(U,U)), (-4*m*(m+1), U))
        V = clean(mul(JAC, mult, expFI), OUT)
        assert V.get(0,0) % 2 == 1
        for i,c in V.items():
            if i > 0:
                assert i < 127
                assert val(c) >= (1 if i == 1 else 2+i.bit_count())
                minima[i] = min(minima.get(i, 8), val(c))
    print("All 256 parameter classes modulo 256 PASS")
    print("Positive indices with v < 8, minimum valuations:", sorted(minima.items()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Please enable assertions.")
    check()

