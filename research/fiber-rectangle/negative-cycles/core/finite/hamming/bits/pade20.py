"""Certify every pole of the [20/20] approximants to B_2[W], B_2[C].

Python 3.10+, no dependencies. Centers were suggested by numerical roots.
All checks below use integers and exact rational arithmetic.
"""
from fractions import Fraction as F
from math import comb, factorial, lcm

# (Re, Im) in units of D^-1, radii EPS/D.
D = 10**9
EPS = 100
W_CENTERS = [
    (-2007395321, 0),
    (-2039405064, 0),
    (-2098843618, 0),
    (-2189140051, 0),
    (-2315838457, 0),
    (-2487460749, 0),
    (-2717020257, 0),
    (-3024808567, 0),
    (-3443944126, 0),
    (-4910990894, 0),
    (-6410381868, 0),
    (-8372503915, 0),
    (-10848264633, 0),
    (-13518793772, 0),
    (-12800673541, -8624504261),
    (-12800673541, 8624504261),
    (-4802204539, -19872448718),
    (-4802204539, 19872448718),
    (-89051797540, 0),
    (-1772391079196, 0),
]
C_CENTERS = [
    (2049737568, 0),
    (2099359602, -145790467),
    (2099359602, 145790467),
    (2225102060, -153862615),
    (2225102060, 153862615),
    (2248311540, 0),
    (2677605523, -160888363),
    (2677605523, 160888363),
    (2848960015, 0),
    (3368933828, 0),
    (4331420772, 0),
    (5473295970, 0),
    (7157478803, 0),
    (9853582962, 0),
    (14611643934, 0),
    (24308483917, 0),
    (49717594629, 0),
    (174776871274, 0),
    (-385651015298, -611016974230),
    (-385651015298, 611016974230),
]


def series(N=40):
    # g = W W', K = W^3/x^2.
    w, g = [0, 1], [0, 1]
    for n in range(2, N+1):
        w.append(sum(w[i]*(1-2*(n-i))*g[n-i] for i in range(1, n)))
        g.append(sum(i*w[i]*w[n+1-i] for i in range(1, n+1)))

    def deriv(q):
        return [0]+[sum(k*q[k]*w[n+1-k] for k in range(1, n+1))
                    for n in range(1, N+1)]

    f = deriv(deriv(g))
    w2 = [0, 0]+[sum(w[k]*w[n-k] for k in range(1, n)) for n in range(2, N+2)]
    K = [0]+[sum(w[k]*w2[n+2-k] for k in range(1, n+1)) for n in range(1, N+1)]
    c = [0]
    for m in range(1, N+1):
        b = [F(0)]*m+[F(1)]
        for k in range(m-1, 0, -1):
            b[k] = F(2*k*k, m-k)*sum((r+1)*K[r-k]*b[r] for r in range(k+1, m+1))
        c.append(sum(b[i]*f[i] for i in range(1, m+1)))
    assert w[:5] == [0, 1, -1, 10, -229]
    assert c[:5] == [0, 1, -9, 54, 375]
    return w, c


def integral(poly):
    d = lcm(*(a.denominator for a in poly))
    return [int(d*a) for a in poly]


def coprime_mod(p, q, prime=1000000007):
    # Preserving both degrees means a common positive-degree factor over Q
    # would survive reduction (Gauss lemma).
    assert p[-1] % prime and q[-1] % prime
    a = [x % prime for x in p]
    b = [x % prime for x in q]
    while b:
        while len(a) >= len(b):
            shift = len(a)-len(b)
            factor = a[-1]*pow(b[-1], -1, prime) % prime
            for i, x in enumerate(b):
                a[shift+i] = (a[shift+i]-factor*x) % prime
            while a and a[-1] == 0:
                a.pop()
        a, b = b, a
    assert len(a) == 1


def denominator(coeff):
    y = [F(v)/factorial(2*k) for k, v in enumerate(coeff)]
    mat = [[y[i-j] for j in range(1, 21)]+[-y[i]] for i in range(21, 41)]
    for j in range(20):
        k = next(i for i in range(j, 20) if mat[i][j])
        mat[j], mat[k] = mat[k], mat[j]
        mat[j] = [v/mat[j][j] for v in mat[j]]
        for i in range(20):
            if i != j:
                mat[i] = [a-mat[i][j]*b for a, b in zip(mat[i], mat[j])]
    q = [F(1)]+[row[-1] for row in mat]
    prod = [sum(q[j]*y[i-j] for j in range(min(i, 20)+1)) for i in range(41)]
    assert not any(prod[21:])
    p, q = integral(prod[:21]), integral(q)
    coprime_mod(p, q)
    return q


def certify(q, centers):
    assert len(centers) == len(q)-1 == 20
    assert all((p-r)**2+(s-t)**2 > 4*EPS**2
               for i, (p, s) in enumerate(centers) for r, t in centers[:i])
    for p, s in centers:
        assert s == 0 or abs(s) > EPS
        assert abs(p) > 2*D+EPS
        # Expand D^20 Q((p+i*s+EPS*z)/D) with Gaussian integer coefficients.
        powers = [(1, 0)]
        for _ in range(20):
            a, b = powers[-1]
            powers.append((a*p-b*s, b*p+a*s))
        coeff = []
        for h in range(21):
            coeff.append(tuple(abs(sum(q[k]*D**(20-k)*comb(k, h)*powers[k-h][j]
                                       for k in range(h, 21)))*EPS**h for j in (0, 1)))
        # On |z|=1 the linear term strictly dominates all other terms.
        assert max(coeff[1]) > sum(a+b for h, (a, b) in enumerate(coeff) if h != 1)
    # A disk centered on the real line contains just one zero. It must be real.
    return (sum(s == 0 and p < 0 for p, s in centers),
            sum(s == 0 and p > 0 for p, s in centers),
            sum(s != 0 for p, s in centers))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    print('Counts: negative, positive, nonreal. Disjoint disk radius = 1e-7.')
    for tag, coeff, centers in zip(('W', 'C'), series(), (W_CENTERS, C_CENTERS)):
        counts = certify(denominator(coeff), centers)
        assert counts == ((16, 0, 4) if tag == 'W' else (0, 12, 8))
        print(tag, counts)
