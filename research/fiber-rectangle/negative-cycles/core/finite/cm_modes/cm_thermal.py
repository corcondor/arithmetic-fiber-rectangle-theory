"""Spectral, monotonicity and thermal checks for the two CM kernels.

Original questions by Yuta Shibahara (corcondor).
Joint research by Yuta Shibahara and AI. Python >=3.10, standard library.
All sign tests are rational. Decimal outputs are diagnostics only.
"""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import comb
from cm_primes import pi, S, j_series, multiply, kernel
from cm_modes import invert, direct, small, tr, exact

if not __debug__:
    raise RuntimeError("Leave assertions enabled")


def weighted(w):
    """Return n times the Euler multiplicities by integer subtraction."""
    a = w[:]
    a[0] = 0
    for k in range(1, len(a)):
        for m in range(2*k, len(a), k):
            a[m] -= a[k]
    return a


def check_basis(a, b, w, c):
    n = len(a)-1
    for name, g in (("linear", a), ("five times quadratic", b)):
        # First differences of order four. The sequence starts at 1.
        u = multiply(g, [1, -4, 6, -4, 1]+[0]*(n-4))
        assert u[0] == 0 and min(u[1:]) > 0
        print(name, "fourth differences 1..5:", *u[1:6])
        if g is a:
            assert all(y <= 766*x for x, y in zip(u[1:], u[2:]))
            assert all(y <= 78*x for x, y in zip(a[2:], a[3:]))
        else:
            assert all(y < 157*x for x, y in zip(g[4:], g[5:]))
        assert all(comb(k+2, 3) >= k*k for k in range(1, 200))
        f = [i*x for i, x in enumerate(g)]
        u = weighted(f)
        assert all(3*x < 4*y < 5*x for x, y in zip(f[1:], u[1:]))
        print(name, "positive consecutive cross products for n=1..3")
        for p, t in ((f, w), (u, c)):
            delta = [p[i]*t[i+1] - p[i+1]*t[i] for i in range(1, n)]
            print(*delta[:3])
            assert min(delta) > 0
    k = F(17*744, 13*984)*F(300, 299)
    lb = 504*(F(502, 503)-k*F(300, 504)**4)/(F(504, 503)+k*F(300, 504)**3)
    assert lb > 350 > F(5, 4)*157*F(5, 3)
    assert F(2*78*196884, 196884-F(48, 5)*78) < 157
    assert all(y > 350*x for x, y in zip(w[4:], w[5:]))
    assert all(y > 350*x for x, y in zip(c[4:], c[5:]))
    assert 196884 > F(48, 5)*766
    print("ratios strictly decreasing through", n, "for both basis vectors")


def data(n=192):
    j = j_series(n+3)
    v = kernel(j, 1728)
    u = kernel(j, 0)
    w = [0]+[exact(13*x+17*y, 144) for x, y in zip(v[1:n+1], u[1:n+1])]
    c = weighted(w)
    assert c == [i*x for i, x in enumerate(invert(w))]
    a = [0]+j[2:n+2]
    ss = multiply(a, a)
    b = [0]+[10*j[i+2]-48*a[i]+5*ss[i] for i in range(1, n+1)]
    # Independent Laurent convolution. Input j above is q*j(q).
    j0 = j[:]
    j0[1] -= 1728
    jsq = multiply(j, j)
    j0sq = multiply(j0, j0)
    assert all(6*b[k] == 13*j0sq[k+2]+17*jsq[k+2]
               for k in range(1, n+1))
    check_basis(a, b, w, c)
    R = tr.trace(small(3))
    assert R[0]+1728*R[1]+1728**2*R[2] == 1728
    assert R[1]+3456*R[2] == -F(802193458133, 262144)
    assert R[2] == -F(27311223015, 16777216)
    denom = 2**24
    for lam in (1, 48*denom):
        X = direct(R, denom, lam, 1728, j, v, n)
        Y = direct(R, denom, lam, 0, j, u, n)
        h = [0]+[F(13*X[k+2]+17*Y[k+2], 144*denom) for k in range(1, n+1)]
        assert 13*X[2]+17*Y[2] == 360*144*denom
        for i in range(1, n+1):
            expected = -F(i, 144)*(30*lam*(R[1]+3456*R[2])*a[i]+
                                    3*lam**2*R[2]*b[i])
            assert h[i]-1728*w[i] == expected
        print("lambda", lam, "h_n/w_n and excess (rounded)")
        with localcontext() as ctx:
            ctx.prec = 22
            for k in (1, 2, 3, 4, 5, 10, 17, 31, 41, 96):
                x = h[k]/w[k]-1728
                y = D(x.numerator)/D(x.denominator)
                print(k, f"{1728+y:.15g}", f"{y:.6E}")
        if lam == 1:
            poles = [F(13*X[k]+17*Y[k], 144*denom) for k in (0, 1)]
            assert poles == [-F(45518705025, 134217728), -F(32005804656275, 50331648)]
            heat = h
            diff = weighted([x-1728*y for x, y in zip(heat, w)])
            assert all(v > 0 for v in diff[1:])
            assert all(diff[i]*c[i+1] > diff[i+1]*c[i] for i in range(1, n))
    return w, c, heat


def diagnostics(w, c, h):
    with localcontext() as ctx:
        ctx.prec = 250
        def atan_inv(m):
            t = D(1)/m
            h = t
            acc = h
            for k in range(1, 190):
                h = -h*t*t
                acc += h/(2*k+1)
            assert abs(h) < D("1e-255")
            return acc
        p = 16*atan_inv(5)-4*atan_inv(239)
        assert pi().lo <= p*S <= pi().hi
        a, b = D(13)/72, D(17)/48
        v, u, t = (2*p).exp(), (D(3).sqrt()*p).exp(), p.exp()
        print("n, relative w error after three terms, mode error after four terms (rounded)")
        for n in (6, 10, 20, 40, 60, 100):
            first = a*v**n
            rhs = first+b*(-u)**n+a*(-t)**n
            e = (D(w[n])-rhs)/first
            fourth = a*t**n+b*(-u)**(n//2) if n % 2 == 0 else D(0)
            f = (D(c[n])-rhs+fourth)/first
            print(n, f"{e:.5E}", f"{f:.5E}")
            assert abs(e) < 6*(-4*n*p/3).exp()
            assert abs(f) < 6*(-4*n*p/3).exp()
        # Compare the truncated sum to the finite principal-part formula.
        # The decimal evaluations are diagnostics without interval bounds.
        ctx.prec = 64
        def dec(x):
            return D(x.numerator)/D(x.denominator)
        B = sum(dec(h[k]-1728*w[k])*v**(-k) for k in range(1, len(h)))
        closed = dec(F(32005804656275, 50331648))*v+dec(F(45518705025, 134217728))*v*v
        assert abs(B/closed-1) < D("1e-60")
        print("excess via principal part and sum through", len(h)-1, f"{B:.18g}")
        print("coefficient of beta-2*pi in mean ratio", f"{B/a:.18g}")
        # On the physical interval, compare raw sums to modular evaluations.
        # For small gaps the energy tail is slow. Remove the dominant pole.
        print("gap, mean energy, mean ratio (pole-subtracted, rounded)")
        z = j_series(90)
        for gap in ("1", "0.1", "0.01", "0.000001", "1e-10", "1e-14"):
            g = D(gap)
            x = (-g).exp()/v
            E = a/(g.exp()-1)+sum((D(w[k])-a*v**k)*x**k for k in range(1, len(w)))
            excess = sum(dec(h[k]-1728*w[k])*x**k for k in range(1, len(h)))
            val = sum(D(coeff)*x**(k-1) for k, coeff in enumerate(z))
            derivative = sum(D((k-1)*coeff)*x**(k-1) for k, coeff in enumerate(z))
            check = -derivative*(D(13)/(val-1728)+D(17)/val)/144-D(5)/24
            assert abs(E/check-1) < D("1e-28")
            print(gap, f"{E:.14g}", f"{1728+excess/E:.17g}")


if __name__ == "__main__":
    diagnostics(*data())
    print("Exact monotonicity checks and decimal diagnostics passed.")
