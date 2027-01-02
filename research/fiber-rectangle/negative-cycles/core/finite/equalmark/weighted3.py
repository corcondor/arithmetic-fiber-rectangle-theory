"""Ternary certificate for the physical mark and the two-offset tower.
Python 3.10+, standard library only. See weighted3.md for the proof.
"""
from fractions import Fraction
from math import comb, factorial

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


class P(dict):
    """F3[z,t], keys are (z exponent, t exponent)."""
    def __init__(self, a=0):
        if type(a) is int:
            a = {(0, 0): a}
        super().__init__({e:v % 3 for e,v in a.items() if v % 3})

    def __add__(self, b):
        r = dict(self)
        for e,v in P(b).items():
            r[e] = r.get(e, 0) + v
        return P(r)

    __radd__ = __add__

    def __neg__(self):
        return P({e:-v for e,v in self.items()})

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return b + (-self)

    def __mul__(self, b):
        b = P(b)
        c = {}
        for (r,i),v in self.items():
            for (s,j),w in b.items():
                e = (r+s,i+j)
                c[e] = c.get(e, 0) + v*w
        return P(c)

    __rmul__ = __mul__

    def __pow__(self, n):
        assert type(n) is int and n >= 0
        r = P(1)
        for _ in range(n):
            r *= self
        return r

    def D(self):
        return P({(r,i):r*v for (r,i),v in self.items()})


z, t = P({(1,0):1}), P({(0,1):1})
c = 1+t
B = 1-(t*t-t)*z**3 + (t*t-t+1)*(z**2-z)
d = 1+z**3


def deriv(f, s=0):
    """d times T on x^s f after removing x^s."""
    return (1+z)**2*(f.D()+s*f)


def bundle(f, g):
    """Return d^3 times the reduced two-layer operator applied to (f,g)."""
    p = f.D()-z*(f.D().D()-f.D()).D()
    u = g.D()
    v = u.D()+(t-1)*u
    r = u-z*(v.D()+t*v)
    h = z*((2-t)*B*deriv(deriv(deriv(f))) +
           (4-2*t)*deriv(B,c)*deriv(deriv(f)) +
           deriv(deriv(B,c),c)*deriv(f))
    return d**3*p, d**3*r+d*h


def operator_checks():
    # Marked Y = x^c B modulo a factor killed by D.
    a = B.D()
    assert not ((1+z)*(a+z*(t-1)*(a.D()+(2*t+1)*a))
                +z*((t-1)*(a+t*B)+B))
    for j in range(3):
        for f,g in [(z**j,P()),(P(),z**j)]:
            left = bundle(*bundle(*bundle(f,g)))
            right = tuple(d**6*u for u in bundle(f,g))
            assert left == right
    print("F3[z,t] marked seed and six operator columns PASS")


def tower(M, j, b):
    """First variation with one label at frequency j, offset parameter b.
    x[n], y[n], q[n], v[n] carry the factor (n-1)!.
    """
    t0 = j-1
    x, y = [0,1], [0,1]
    for n in range(2,M+1):
        xx, yy = 0, 0
        for i in range(1,n):
            l, w = n-i, n-i+t0
            g = comb(n-2,i-1)*x[i]
            xx += g*x[l]*(i*l*l-2*l**3)
            yy += g*y[l]*((b-2)*i**3-2*w**3-(b-1)*i*w*w+i*i*w)
        x.append(xx)
        y.append(yy)
    q = [x[i]*i**4 for i in range(M+1)]
    v = [y[i]*(i+t0)**4 for i in range(M+1)]
    for a in range(1,M+1):
        N = factorial(a-1)
        assert q[a] % N == v[a] % N == 0
        yield q[a]//N, v[a]//N
        for n in range(M,a,-1):
            qq, vv = (n-a)*q[n], (n-a)*v[n]
            for i in range(1,n-a+1):
                l, w, h = n-i, n-i+t0, i+t0
                g = (n-1)*comb(n-2,i-1)
                qq += g*x[i]*q[l]*(2*l**3+4*i*l*l+i*i*l)
                vv += g*x[i]*v[l]*(2*w**3+(4+b)*i*w*w+(1+2*b)*i*i*w)
                vv += g*y[i]*q[l]*((2-b)*l**3+(4-2*b)*h*l*l+h*h*l)
            q[n], v[n] = qq, vv


def interpolated(m, values):
    """Normalize by 3^floor((m-1)/3), reduce to F3 and express in c=1+t."""
    values = list(values[:2*m+1])
    coeff, base = [0]*len(values), [1]
    for i in range(len(values)):
        for k,e in enumerate(base):
            coeff[k] += Fraction(e*values[0], factorial(i))
        values = [y-x for x,y in zip(values, values[1:])]
        base = [x-(i+1)*y for x,y in zip([0]+base,base+[0])]
    e = 3**((m-1)//3)
    assert all(v.denominator == 1 and int(v) % e == 0 for v in coeff)
    return sum(int(v)//e * c**i for i,v in enumerate(coeff))


def checks():
    h = {
        0: -c*(c-1)*(c**4+c**3+c**2+c+1),
        1: (c-1)**2*(c**4-c**3+c**2-c+1),
        2: (c-1)**6,
        3: (c+1)*(c**5-c**4-c-1),
        4: -c**3,
        5: -c**2*(c+1)**2,
        6: c**4+c**2+c+1,
        7: -(c+1)**2*(c**4+c**3+c**2+c+1),
        8: -(c**3+c**2+c-1)*(c**3-c**2-c-1),
    }
    base = {2: -(c+1)*(c-1)**3, 3: -(c+1)**2*(c-1)**3,
            4: (c+1)**3*(c-1)**3*(c**2-c-1)}
    M = 19
    for r in range(9):
        assert h[r]*h[(r+3)%9]*h[(r+6)%9] == h[r%3]*h[r%3+3]*h[r%3+6]
    table = [list(tower(M, j, -2*(j-1))) for j in range(1,2*M+2)]
    U = {}
    for m,row in enumerate(zip(*table),1):
        vals = []
        for j,(a,g) in enumerate(row,1):
            assert (j*a+g) % (j*(m+j)) == 0
            vals.append((-1)**(m+1)*(j*a+g)//(j*(m+j)))
        U[m] = interpolated(m, vals)
        if m in base:
            assert U[m] == base[m]
        if m >= 2:
            assert vals[0] % (3**((m-1)//3+1)) == 0
        if m >= 5:
            assert U[m] == h[(m-3)%9]*U[m-3]
        print("m",m,"V(1)",vals[0],"normalized mod 3 order at 1",
              min(i for r,i in U[m]))
    assert all(h.values())
    print("Initial polynomials and all nine multipliers PASS")
    print("At frequency 5, m=2, d for b=0 vs b=-8",
          list(tower(2,5,0))[-1][1], list(tower(2,5,-8))[-1][1])


if __name__ == '__main__':
    operator_checks()
    checks()
