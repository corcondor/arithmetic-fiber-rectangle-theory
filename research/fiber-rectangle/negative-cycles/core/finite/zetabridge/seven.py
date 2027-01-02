"""Second 7-adic digit certificate. Run unoptimized, Python 3, python-flint 0.9.0."""
from flint import nmod_poly

if not __debug__:
    raise RuntimeError("Enable assertions")


def poly(v):
    return nmod_poly(v, 49)


z = poly([0, 1])
points = [1, -1, 2, -2, 3]
lift = [pow(b, 7, 49) for b in points]
forms = [z] + [1 - z*pow(b, -1, 49) for b in points]
lead = -81*pow(8, -1, 49) % 49
exps = {0: [1, -3, 1, 0, -4, 5], -1: [1, -6, 0, 0, 19, -14]}
c = {0: [11, 29, 0, 47, 11], -1: [23, 24, 0, 36, 15]}
b = {0: [0, 27, 0, 3, 19], -1: [24, 0, 0, 46, 28]}
assert all((x + 2*y - u) % 49 == 0
           for x, y, u in zip(exps[0][1:], c[-1], exps[-1][1:]))


def check_pullbacks():
    # Seven moments of each Cartier image, not seven samples of L_m.
    step = 7**3
    n = 7*step + 5
    w, v = [0, 1], [0, 1]
    for i in range(2, n+1):
        w.append(sum((1-2*j)*v[j]*w[i-j] for j in range(1, i)) % 49)
        v.append(sum(j*w[j]*w[i+1-j] for j in range(1, i+1)) % 49)
    W, V = poly(w), poly(v)
    K = [int(a) for a in (W**3).coeffs()[2:n+3]]
    beta = poly(((W**2)*V.derivative() - V**2*25).coeffs()[1:n+2])
    unit = -2*(z-3)**5*(z+1)*(3*(z-1)**3*(z+2)**4).inverse_series_trunc(n)
    X = (z*unit).truncate(n)
    J = (X.derivative()*unit.inverse_series_trunc(n)).truncate(n)
    assert int(X[1]) == lead

    def test(A, weights):
        theta = (J*A.truncate(n).compose_mod(X, z**n)).truncate(n)
        got = [int(theta[step*i]) for i in range(1, 8)]
        assert got == [sum(u*pow(a, -i, 49) for a,u in zip(lift, weights)) % 49
                       for i in range(1, 8)]
        return got

    for t in (0, -1):
        u, g = [0], [1]
        for i in range(1, n+1):
            u.append(sum(K[j]*g[i-j] for j in range(1, i+1)) % 49)
            g.append(-2*(3*t*t+2*t-(3*t+1)*i+i*i)*u[i] % 49)
        print("t", t, "U moments", test(poly(u), c[t]))
        print("t", t, "seed moments", test(z**(-t)*beta*poly(g), b[t]))


def product(d):
    r = poly([1])
    for g, j in zip(forms, d):
        assert j >= 0
        r *= g**j
    return r


def cartier_poly(p):
    return poly(p.coeffs()[::7])


def cartier49(p, d):
    # Input p / product(d). Write product(h)^7 / product(d) as a polynomial.
    h = [(j+6)//7 for j in d]
    q = product(h)
    p = p * product([7*y-x for y,x in zip(h,d)])
    q7 = poly([int(q[i//7]) if i % 7 == 0 else 0
               for i in range(q.degree()*7+1)])
    return cartier_poly(p*(2*q7-q**7)), [2*i for i in h]


def cartier7(p, d):
    h = [(j+6)//7 for j in d]
    return cartier_poly(p*product([7*y-x for y,x in zip(h,d)])), h


def div7(p):
    assert all(int(a) % 7 == 0 for a in p.coeffs())
    return poly([int(a)//7 for a in p.coeffs()])


def initial(t, e):
    # psi_t F_0^(-7e). Linear factors with Teichmueller poles use a
    # first order expansion with denominators (1-z/u)^2.
    d = [0, 2, 2, 2, 2, 2]
    p = poly([0])
    for j, (g,u,w,v) in enumerate(zip(forms[1:], points, lift, b[t]), 1):
        h = d.copy()
        h[j] = 0
        iv = pow(u, -1, 49)
        p += product(h)*z*iv*(g-(w-u)*iv)*v
    r = [x+y*7*e for x,y in zip(d, exps[t])]
    p *= product([max(-i,0) for i in r])*pow(lead, -7*e, 49)
    return p, [max(i,0) for i in r]


def frobenius_error(t):
    d = [0]+[7]*5
    p = product(d)*((pow(lead, 6, 49)-1)//7)
    for j, (g,u,v) in enumerate(zip(forms[1:], points, exps[t][1:]), 1):
        h = d.copy()
        h[j] = 0
        p += product(h)*div7(g**7-(1-z**7*pow(u, -1, 49)))*v
    return p, d


def red(p):
    return nmod_poly([int(i) for i in p.coeffs()], 7)


class Rat:
    """Rational functions over F_7."""

    def __init__(self, p, q):
        assert not q.is_zero()
        r = p.gcd(q)
        self.p = p//r
        self.q = q//r

    def euler(self):
        return Rat((self.p.derivative()*self.q-self.p*self.q.derivative())*red(z), self.q**2)

    def __truediv__(self, other):
        return Rat(self.p*other.q, self.q*other.p)

    def __sub__(self, other):
        return Rat(self.p*other.q-other.p*self.q, self.q*other.q)

    def degree(self):
        return max(self.p.degree(), self.q.degree())


def descend(t, e):
    d = exps[t]
    f = Rat(red(product([max(i,0) for i in d])),
            red(product([max(-i,0) for i in d])))
    J = f.euler()/f
    p, den = initial(t,e)
    for _ in range(2 if t == 0 else 1):
        p, den = cartier49(p, den)
    r, s = cartier49(p, den)
    A = Rat(red(div7(r)), red(product(s)))
    g, u = frobenius_error(t)
    l, w = cartier7(p*g, [x+y for x,y in zip(den,u)])
    B = Rat(red(l), red(product(w)))
    R = (A-(B/J).euler())/J
    value = int(R.p(0)/R.q(0))
    assert value
    if t == 0:
        assert R.degree() <= 13 and not R.q(2) and R.p(2)
        assert f.q(2)
        print("t", t, "e", e, "R(0)", value, "degree", R.degree(), "pole at 2")
    else:
        M = R.euler()/J/R
        N = M.euler()/J
        assert M.degree() <= 5 and N.degree() <= 10
        assert M.p.gcd(N.p) == red(z)
        assert M.p.derivative()(0) and M.q(0) and N.q(0)
        assert M.p.degree() == M.degree()
        print("t", t, "e", e, "R(0)", value, "deg M,N", M.degree(), N.degree(), "gcd z")
    return value


def main():
    check_pullbacks()
    for t,es,vals in [(0, [29,37,38,39,43], [4,1,2,1,1]),
                      (-1, [4,5,6], [4,5,1])]:
        assert [descend(t,e) for e in es] == vals
    # T_{7^h} with h >= 4, via the constant term formula.
    p, d = initial(0,1)
    assert d[0] == 7
    assert int((p*product([0]+d[1:]).inverse_series_trunc(8))[7]) == 7
    print("T_{7^h} mod 49 for h >= 4 equals 7")


if __name__ == "__main__":
    main()
