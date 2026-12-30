"""Finite checks of the power observations, tree identity and limiting laws.

Yuta Shibahara (corcondor) proposed connecting 1728, 41 and CM.
Joint research by Yuta Shibahara and AI. Python >= 3.10, standard library.
No sampling. The last tables are numerical diagnostics, not interval claims.
"""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import comb, factorial, gcd
from cm_primes import S, pi, multiply, j_series, kernel, sigma
from cm_modes import invert, exact

if not __debug__:
    raise RuntimeError("Leave assertions enabled")


def faber(n=24):
    """Eliminate principal parts in j^a, independently of the log derivative."""
    j = j_series(2*n)
    q = [[1]+[0]*(2*n)]
    for _ in range(n):
        q.append(multiply(q[-1], j))
    coef = []
    for a in range(1, n+1):
        v = q[a][:a+n+1]
        pol = [0]*a+[1]
        for r in range(a-1, -1, -1):
            pol[r] = -v[a-r]
            for i in range(r+n+1):
                v[a-r+i] += pol[r]*q[r][i]
        assert v[:a+1] == [1]+[0]*a
        coef.append(v[a:])
        for y in (0, 744, 864, 1728, -19, 8000):
            assert sum(x*y**i for i, x in enumerate(pol)) == kernel(j[:a+1], y)[a]
    for a in range(1, n+1):
        for b in range(1, n+1):
            assert b*coef[a-1][b] == a*coef[b-1][a]
    print("Direct Faber polynomial evaluations", 6*n, "reciprocity pairs", n*n)
    # Signed differences with finitely many levels test equations (40),(41).
    u = [0]+[(-1)**i*(i*i+1) for i in range(1, n+1)]
    b = u[:]
    for i in range(n, 0, -1):
        b[i] -= sum(b[2*i::i])
        assert sum(b[i::i]) == u[i]
    for a in range(1, n+1):
        def functional(v):
            g = [0]+[i*x for i, x in enumerate(v[1:], 1)]
            for l in range(1, n+1):
                for i in range(2*l, n+1, l):
                    g[i] -= g[l]
            return -sum(x*y for x, y in zip(u, g))
        assert functional(coef[a-1]) == -a*sum(b[i]*coef[i-1][a] for i in range(1, n+1))
    # q^a P_a^*(j). Compare the transformed moments with the exact generating
    # function of log(1-(Y-864)z+432^2 z^2) after geometric substitution.
    size = 2*n+1
    step = j[:]
    step[1] -= 864
    p0, p1 = [2]+[0]*(size-1), step
    y = [[1]+[0]*(size-1)]
    for _ in range(n):
        y.append(multiply(y[-1], step))
    for a in range(1, n+1):
        for i in range(1, n+1):
            direct = 0
            for t in range(0, (a-1)//2+1):
                k = a-2*t
                direct += exact(a*comb(k+t-1, t)*(-432**2)**t, k)*y[k][i+k]
            assert p1[a+i] == direct
        w = multiply(p1, step)
        p0, p1 = p1, [x-432**2*z for x, z in zip(w, [0, 0]+p0[:-2])]
    print("Signed inversion and Chebyshev Laurent checks", n, n*n)


def forests(n=24):
    """q(s+1/x)=x*(q*j(q)-s*q), with the right-hand q a series in x."""
    j = j_series(n)
    one = [1]+[0]*n
    def compose(poly, x):
        h = [0]*(n+1)
        for c in reversed(poly):
            h = multiply(h, x)
            h[0] += c
        return h

    qinv, walks = {}, {}
    for s in (0, 744, 864, 1728, -19):
        j0 = j[:]
        j0[1] -= s
        z = [0]*(n+1)
        for _ in range(n):
            z = [0]+compose(j0, z)[:-1]
        assert z[1:4] == [1, 744-s, (744-s)**2+196884]
        qinv[s] = z
        h = one
        zps = [one]
        w = [0]
        for a in range(1, n+1):
            zps.append(multiply(zps[-1], z))
            h = multiply(h, j0)
            for k in range(1, a+1):
                assert a*zps[k][a] == k*h[a-k]
            assert zps[a][a] == 1
            w.append(sum(k*h[a-k]*11**k for k in range(1, a+1)))
        walks[s] = w
        print("s, inverse through x^5", s, *z[1:6])
    # Same inverse at shifted cusp parameters.
    for s in qinv:
        subs = [0]+[(744-s)**i for i in range(n)]
        assert compose(qinv[744], subs) == qinv[s]
    for a in range(1, n+1):
        assert walks[0][a] == sum(comb(a, k)*744**(a-k)*walks[744][k]
                                  for k in range(a+1))
    assert gcd(984, 744) == 24 and F(984, 1728) == F(41, 72)
    assert -(-984*16) == 384*41
    assert 16*(192-984+900) == 1728
    print("Forest polynomial coefficient checks", 5*n*(n+1)//2)
    print("Binomial comparisons", n)


def symbolic():
    # G0 = f, G1 = (x^4 - 6 x^2 + 3)f. Integrate the moments against
    # alpha dx/x by expansion in y=x^2 and the integer gamma integral.
    alpha = F(13, 72)
    g = (3, -6, 1)
    def moment(j, k):
        p = [1]
        for _ in range(k):
            q = [0]*(len(p)+2)
            for i, v in enumerate(p):
                for r, w in enumerate(g):
                    q[i+r] += v*w
            p = q
        return alpha**(1-j)/2*sum(x*factorial(i+j-1)*F(2, j)**(i+j)
                                  for i, x in enumerate(p))
    assert (moment(1, 0), moment(1, 1)) == (1, -1)
    assert [moment(2, k) for k in range(3)] == [c/(2*alpha) for c in (1, -3, 21)]
    for j in range(1, 17):
        assert moment(j, 0) == (2/alpha)**(j-1)*factorial(j-1)/j**j
    print("Poisson cumulants through 16, means, variances, covariance OK")
    print("alpha, variance, kappa", alpha, moment(2, 0), F(31, 8*72*41))


# Fixed point convolutions. The least retained probability is 10^-52.
# Pack the nonnegative coefficients in base 2^(8*BYTES) and multiply.
BASE, BYTES = 10**52, 48


def convolve(a, b):
    def packed(v):
        return int.from_bytes(b"".join(x.to_bytes(BYTES, "little") for x in v), "little")
    low, x = a
    j, y = b
    assert sum(x)*sum(y) < 1 << (8*BYTES)  # excludes carries in any coefficient
    p = packed(x)
    z = (p*(p if x is y else packed(y))).to_bytes((len(x)+len(y)-1)*BYTES, "little")
    t = [int.from_bytes(z[i:i+BYTES], "little")//BASE for i in range(0, len(z), BYTES)]
    start = next(i for i, u in enumerate(t) if u)
    end = len(t)-next(i for i, u in enumerate(reversed(t)) if u)
    return low+j+start, t[start:end]


def initial(a, step):
    x = (0, [BASE])
    while a:
        if a % 2:
            x = convolve(x, step)
        a //= 2
        if a:
            step = convolve(step, step)
    return x


def numerical(maxpower=12):
    with localcontext() as ctx:
        ctx.prec = 78
        p = D(pi().lo)/S
        r = (-2*p).exp()
        e = 1+240*sum(D(a)*r**i for i, a in enumerate(sigma(3, 64)))
        alpha, kappa = D(13)/72, D(31)/(8*72*41)
        print("Walk variance at lengths 72 and 41", f"{36*e:.20f}")
        j = j_series(160)
        v, u = kernel(j, 1728), kernel(j, 0)
        c = invert([0]+[exact(13*a+17*b, 144) for a, b in zip(v[1:], u[1:])])
        def law(s):
            t = [int(a*r**(i-1)*BASE/(1728-s)) for i, a in enumerate(j[:42])]
            t[1] = int(D(744-s)*BASE/(1728-s))
            assert abs(sum(t)-BASE) <= len(t)
            return (-1, t)

        walk = [initial(72, law(0)), initial(41, law(744))]
        # Exact means for these two readings follow from E max(S,0).
        # For covariances, use n*c_n*r^n ~ alpha beyond n=160.
        print("Numerical diagnostics. m, E C, E m(B-C)/kappa, Var C, covariance/kappa,"
              " Var(m(B-C))/kappa^2")
        for power in range(maxpower+1):
            m = 2**power
            h = (36*m*e).sqrt()
            sc = (2*p).sqrt()/h
            sheets = []
            for low, part in walk:
                assert low < 0 and abs(sum(part)-BASE) < 10**11
                sheets.append([D(x)/BASE for x in part[-low:]])
            top = max(map(len, sheets))
            for data in sheets:
                data.extend([D(0)]*(top-len(data)))
            a, b = sheets
            d = [(x-y)*m/kappa for x, y in zip(a, b)]
            means, q = [], []
            for law1 in (b, d):
                means.append(sc*sum(i*y for i, y in enumerate(law1)))
                tmp = [i*y*sc for i, y in enumerate(law1)]
                # H_n = sum_{l | n} mu(n/l) l r^(n-l) P(l)*sc
                for i in range(1, top//2+1):
                    fac = r**i
                    step = fac
                    for k in range(2*i, top, i):
                        if fac < D('1e-60'):
                            break
                        tmp[k] -= tmp[i]*fac
                        fac *= step
                q.append(tmp)
            var = [D(0)]*3
            for n, (b0, d0) in enumerate(zip(*q)):
                if n == 0:
                    continue
                beta = D(n)/alpha if n >= len(c) else 1/(c[n]*r**n*(1-r**n)**2)
                for i, prod in enumerate((b0*b0, b0*d0, d0*d0)):
                    var[i] += beta*prod
            if power in (0, 1, 2, 3, 5, 7, 9, 11, maxpower):
                print(m, *(f"{v:.9f}" for v in means+var))
            if power < maxpower:
                walk = [convolve(z, z) for z in walk]
        desired = [D(1), D(-1)]+[D(k)/(2*alpha) for k in (1, -3, 21)]
        print("limit", *(f"{v:.9f}" for v in desired))
        assert all(abs(x/y-1) < D("0.003") for x, y in zip(means+var, desired))


if __name__ == "__main__":
    faber()
    forests()
    symbolic()
    numerical()
    print("Power observation checks passed.")
