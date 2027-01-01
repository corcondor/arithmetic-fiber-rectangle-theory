"""Check the two-component evolution against the original unscaled one.

Noncommutative symbols with a periodic coefficient array at each
displacement. Test identities in odd characteristic, where division
by 2 is unambiguous and signs are visible. Not a test of integrality.
"""
from math import comb
from random import Random

P, PI = 257, 60
I2, I4 = pow(2, -1, P), pow(4, -1, P)
assert PI**2 % P == 2
PER, MAX, JET = 13, 12, 8
zeros = (0,)*PER


class Band(dict):
    def __init__(self, entries):
        super().__init__()
        for key, w in entries.items():
            w = tuple(x % P for x in w)
            if any(w):
                self[key] = w

    def __rmul__(self, c):
        return Band({k: [c*x for x in a] for k, a in self.items()})

    def __add__(self, other):
        if isinstance(other, int):
            assert other == 0
            return self
        e = dict(self)
        for k, b in other.items():
            e[k] = [x+y for x, y in zip(e.get(k, zeros), b)]
        return Band(e)

    __radd__ = __add__

    def __sub__(self, other):
        return self+(-1)*other

    def __mul__(self, other):
        # (time index, power of p) -> coefficients at the PER sites
        e = {}
        for (t, d), a in self.items():
            for (s, r), b in other.items():
                if t+s > JET or d+r > MAX:
                    continue
                k = (t+s, d+r)
                if k not in e:
                    e[k] = [0]*PER
                row = e[k]
                for i, x in enumerate(a):
                    row[i] += x*b[(i+d) % PER]
        return Band(e)

    def D(self):
        return Band({(t-1, d): [t*x for x in a]
                     for (t, d), a in self.items() if t})

    def parity(self, j):
        return Band({k: a for k, a in self.items() if k[1] % 2 == j})

    def through(self, tmax, dmax=MAX):
        return Band({(t,d): a for (t,d), a in self.items()
                     if t <= tmax and d <= dmax})

    def lower(self):
        assert all(d > 0 for t,d in self)
        return Band({(t,d-1): a for (t,d), a in self.items()})

    def shift(self):
        return Band({k: v[1:]+v[:1] for k,v in self.items()})

    def H(self, i):
        return Band({(t,d): [comb(d//2, i)*x for x in a]
                     for (t,d), a in self.items()})


unit = Band({(0,0): (1,)*PER})
p = Band({(0,1): (1,)*PER})


def bracket(f, g):
    return I4*(f*g-g*f)


def verify(seed, pure):
    rng = Random(seed)
    h = rng.sample(range(P), PER)

    def A(F, offset=0):
        return Band({(t,d): [x*(h[(i+d+offset) % PER]-h[i])**2
                              for i,x in enumerate(a)]
                     for (t,d), a in F.items()})

    # U_tau = [A U, U] / (2 pi). Compute by the original equation.
    U = p if pure else p+Band({(0,d): [rng.randrange(P) for _ in h]
                                for d in range(2, MAX+1)})
    for t in range(JET):
        f = PI*bracket(A(U), U)
        U += Band({(t+1,d): [x*pow(t+1,-1,P) for x in a]
                   for (s,d), a in f.items() if s == t})
    Z = U.parity(1)
    x = PI*U.parity(0)
    W = Z*Z
    # Z = z0 p. Use right shifts, so negative displacements are unnecessary.
    z0 = Z.lower()
    inv = unit
    for _ in range(MAX//2):
        inv = unit+(unit-z0)*inv
    assert inv*z0 == z0*inv == unit

    def con(F):
        return z0*F.shift()*inv

    def delta(F):
        return I2*(con(F)-F)

    def B(F):
        return I2*A(F)

    def Ao(F):
        return A(F*z0,1)*inv

    alpha = Ao(unit)

    def M(F):
        return I2*(Ao(F)-alpha*F)

    j = alpha*delta(x)+2*(bracket(alpha,x)-delta(B(x)))
    # Odd components have their final p removed. The last displacement
    # is lost if MAX is even, so compare only through MAX-2.
    def check(a, b, n=1):
        assert a.through(JET-n, MAX-2) == b.through(JET-n, MAX-2), (seed,n)

    check(j, 2*z0.D()*inv)
    check(x.D(), 2*bracket(B(x),x)-delta(alpha)*W)
    check(W.D(), (j+delta(j))*W)
    bh = [(2**l)*(z0.H(l)*inv) for l in range(MAX//2+1)]
    for l, v in enumerate(bh):
        rhs = 2*bracket(j,v)
        for i in range(1,l+1):
            rhs += (2**(i-1))*(j.H(i)*bh[l-i])
        check(v.D(), rhs)
    for f in (x, alpha, W, bh[1]):
        check(delta(f).D(), delta(f.D())+bracket(j,con(f)))
        # Newton expansion of the multiplier on odd displacements.
        rhs = Band({})
        for l in range(MAX//2+1):
            c = Band({(0,0): [pow(2,-l,P)*sum(
                (-1)**(l-i)*comb(l,i)*(h[(s+2*i+1)%PER]-h[s])**2
                for i in range(l+1)) for s in range(PER)]})
            rhs += c*sum(2**i*(f.H(i)*bh[l-i]) for i in range(l+1))
        check(Ao(f), rhs)

    # Keep the jets of C_n from the original recursion throughout.
    C = A(A(U))
    e, o = 4*B(B(x)), Ao(alpha)
    for n in range(1, JET+2):
        check(C, pow(PI,n-2,P)*e+pow(PI,n-1,P)*(o*Z), n-1)
        if n == JET+1:
            break
        e, o = (e.D()-2*B(bracket(e,x)-delta(o)*W)+2*bracket(e,B(x))
                +(2*bracket(o,alpha)+o*delta(alpha)-alpha*delta(o))*W,
                o.D()+M(delta(e)-o*delta(x))-Ao(bracket(o,x))
                +bracket(e,alpha)+2*bracket(o,B(x))+o*bracket(alpha,x)
                +2*bracket(o,alpha)*delta(x))
        C = PI*C.D()-2*A(bracket(C,U))+2*bracket(C,A(U))
        if n < JET:
            check(e,pow(PI,1-n,P)*C.parity(0),n)
            check(o,pow(PI,-n,P)*(C.parity(1).lower()*inv),n)
    print("passed", seed, "initial shift" if pure else "mixed input",
          "through depth", JET+1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    print("prime", P, "pi", PI, "sites", PER, "max displacement", MAX,
          "jet", JET)
    for seed in [41, 1728, 6912]:
        for pure in [False, True]:
            verify(seed,pure)
