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
        y = sum(z[j-i]*K[i]*(factorial(j-1)//factorial(j-i))
                for i in range(1, j+1))
        z.append(2*(m-j)*(m-j+t)*(m-j+1)*y)
    return sum(Fraction(z[m-i]*B[i]*1, (i+1)*factorial(m-i))
               for i in range(1, m+1))


def ghosts(m, t, n=49):
    mod = 49
    k = [0] + [K[i] % mod for i in range(1, n+1)]
    f = 2*m*(m+t)*(m+1)
    g, u, d = [1], [0], [0]
    for i in range(1, n+1):
        u.append(sum(k[j]*g[i-j] for j in range(1, i+1)) % mod)
        d.append((i*u[i]+f*sum(u[j]*u[i-j] for j in range(1, i))) % mod)
        dd = i*d[i]+f*sum(u[j]*d[i-j] for j in range(1, i))
        g.append(-2*((3*m*m+2*m+t*(2*m+1))*u[i]-(3*m+1+t)*d[i]+dd) % mod)
    return [f*x % mod for x in u]


def red(x, n=7):
    return x.numerator*pow(x.denominator, -1, n) % n



if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for r,e,a,s0 in [(13,1,1,4),(29,2,4,6)]:
        u = ghosts(r,0,196)
        assert all((u[7*d]-u[d])%7 == 0 for d in range(1,29) if d%7)
        assert all((u[7*d]-u[d])%7 == 0 for d in (14,21))
        row = []
        for k,y in [(0,0),(1,0),(0,1)]:
            m,t = r+49*k, 7**e*y
            n = ghosts(m,t)
            assert (n[49]-n[7]) % 49 == 7*s0
            value = red(7**k*factorial(k)*T(m,t)/7/s0**k)
            assert value == (a*(1+k)+2*y) % 7
            row.append(value)
        print(r, "s mod 7:",s0,"normalized affine samples:",row)
    pairs = [[ghosts(29,7*y)[i] for i in (7,49)] for y in (0,1)]
    assert pairs == [[32,25],[18,4]]
    print("ghosts at Z=0,1:",pairs)
    residue = [red(T(29,7*y)) for y in range(7)]
    assert residue == [-2*y*(y+2)*(y*y+2*y+3)%7 for y in range(7)]
    print("T_29(7Z), Z=0..6:",residue)
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"pairnew"))
    from check import dual
    result = dual(7,1,K[1:])
    assert result == (0,5,3)
    print("dual d2,lambda,mu:",result)
    assert [pow(5,j,7) for j in range(1,7)] == [5,4,6,2,3,1]
