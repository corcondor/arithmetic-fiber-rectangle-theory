"""Exact local certificates for the branches 13 and 29. Python 3.10+."""
from fractions import Fraction
from math import factorial


def coefficients(n):
    w, v = [0, 1], [0, 1]
    for i in range(2, n + 1):
        w.append(sum((1-2*j)*v[j]*w[i-j] for j in range(1, i)))
        v.append(sum(j*w[j]*w[i+1-j] for j in range(1, i+1)))

    def op(a):
        return [sum(j*a[j]*w[i+1-j] for j in range(1, i+1)) for i in range(n+1)]

    ww = [sum(w[j]*w[i-j] for j in range(1, i)) for i in range(n+2)]
    k = [0] + [sum(ww[j]*w[i+2-j] for j in range(2, i+2)) for i in range(1, n+1)]
    return op(op(v)), k


B, K = coefficients(196)


def T(m, t):
    # z[j] stores j! times the j-th reversed coefficient.
    z = [1]
    for j in range(1, m):
        y = sum(z[j-i]*K[i]*t**(i-1)*(factorial(j-1)//factorial(j-i))
                for i in range(1, j+1))
        z.append(2*(m-j)**2*(m-j+1)*y)
    return sum(Fraction(z[m-i]*B[i]*t**(i-1), (i+1)*factorial(m-i))
               for i in range(1, m+1))


def ghosts(m, t, n=49):
    mod = 49
    k = [0] + [K[i]*t**(i-1) % mod for i in range(1, n+1)]
    f = 2*m*m*(m+1)
    g, u, d = [1], [0], [0]
    for i in range(1, n+1):
        u.append(sum(k[j]*g[i-j] for j in range(1, i+1)) % mod)
        d.append((i*u[i]+f*sum(u[j]*u[i-j] for j in range(1, i))) % mod)
        dd = i*d[i]+f*sum(u[j]*d[i-j] for j in range(1, i))
        g.append(-2*((3*m*m+2*m)*u[i]-(3*m+1)*d[i]+dd) % mod)
    return [f*x % mod for x in u]


def red(x, n=7):
    return x.numerator*pow(x.denominator, -1, n) % n


def main():
    for r, e, a, b, s in [(13, 1, 1, 5, 4), (29, 2, 4, 4, 6)]:
        g = ghosts(r, 1, 196)
        assert all((g[7*d]-g[d]) % 7 == 0 for d in range(1, 29) if d % 7)
        assert all((g[49*d]-g[7*d]) % 7 == 0 for d in (2, 3))
        assert (g[49]-g[7]) % 49 == 7*s
        # F(0,0), F(1,0), F(0,1) divided by 7.
        values = [red(T(r, 1)/7), red(T(r+49, 1)/s), red(T(r, 1+7**e)/7)]
        assert values == [a, 2*a % 7, (a+b) % 7]
        print(r, "s mod 7", s, "three affine values", values)
    n0, n1 = ghosts(29, 1), ghosts(29, 8)
    assert [(h[7], h[49]) for h in (n0, n1)] == [(32, 25), (4, 46)]
    rows = [red(T(29, 1+7*z)) for z in range(7)]
    assert rows == [3*z*(z**3-2*z*z-z-1) % 7 for z in range(7)]
    assert all((z**3-2*z*z-z-1) % 7 for z in range(7))
    print(29, "N_7, N_49 mod 49", [(h[7], h[49]) for h in (n0, n1)])
    print(29, "T(1+7z) mod 7", rows)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
