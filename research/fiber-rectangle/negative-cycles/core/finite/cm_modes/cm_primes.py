"""Exact CM tests for Part XIII and its extension. Python >= 3.10, stdlib.

Yuta Shibahara (corcondor) proposed the question about 41 and imaginary
quadratic fields. Joint research by Yuta Shibahara and AI.
"""
from dataclasses import dataclass
from functools import cache
from math import gcd, isqrt, factorial

if not __debug__:
    raise RuntimeError("Leave assertions enabled")

# Table 3 of Barquero-Sanchez and Calvo-Monge, JMAA 546 (2025).
# We also enclose the j-values directly and recover each integer separately.
CLASS_ONE = {
    3: 0, 4: 1728, 7: -3375, 8: 8000, 11: -32768, 12: 54000,
    16: 287496, 19: -884736, 27: -12288000, 28: 16581375,
    43: -884736000, 67: -147197952000, 163: -262537412640768000,
}


def forms(d):
    """One representative per primitive class of discriminant -d."""
    assert d > 0 and d % 4 in (0, 3)
    for a in range(1, isqrt(d // 3) + 1):
        for b in range(-a + 1, a + 1):
            c, r = divmod(d + b*b, 4*a)
            if r == 0 and (a < c or a == c and b >= 0) and gcd(a, b, c) == 1:
                yield a, b, c


def classify():
    # Class number one is the one external classification used here.
    primes = [(d+1)//4 for d in CLASS_ONE
              if d % 4 == 3 and (d+1)//4 >= 5]
    assert primes == [5, 7, 11, 17, 41]
    assert all(p % i for p in primes for i in range(2, isqrt(p)+1))
    print("D, j_D, residues of j_D-744 modulo", *primes)
    pairs = []
    for d, j in CLASS_ONE.items():
        assert len(list(forms(d))) == 1
        assert trace(d, 1) == j-744
        print(-d, j, *((j-744) % p for p in primes))
        pairs.extend((p, -d) for p in primes if (j-744) % p == 0)
    assert sorted(pairs) == [(5, -19), (7, -12), (41, -4)]
    assert [(p, D) for p, D in pairs
            if isqrt(D*(1-4*p))**2 != D*(1-4*p)] == [(41, -4)]
    assert len(list(forms(123))) == 2
    assert 2*196884 == 216*1823 and (3*21493760) % 1823 == 1770
    assert all(1823 % r for r in range(2, isqrt(1823)+1))
    assert all((c-744) % 1823 for c in CLASS_ONE.values())
    assert (CLASS_ONE[163] - 744) % 41 == 4
    print("matches (p,D)", sorted(pairs), "h(-123)=2, j(-163) mod 41 = 10")
    # Positive primitive norms and the two horizontal lines.
    assert 5**2+4**2 == 41 and 6**2-6+1 == 31


def sigma(k, n):
    a = [0]*(n+1)
    for i in range(1, n+1):
        for j in range(i, n+1, i):
            a[j] += i**k
    return a


def multiply(a, b):
    assert len(a) == len(b)
    return [sum(v*w for v, w in zip(a, b[i::-1])) for i in range(len(a))]


def j_series(n):
    # Compute q*j via the product q/Delta and E4^3.
    s = sigma(1, n)
    x = [1]
    for i in range(1, n+1):
        q, r = divmod(24*sum(v*w for v, w in zip(s[1:i+1], reversed(x))), i)
        assert r == 0
        x.append(q)
    a = [1] + [240*v for v in sigma(3, n)[1:]]
    for _ in range(3):
        x = multiply(x, a)
    assert x[:4] == [1, 744, 196884, 21493760]
    return x


def kernel(j, c):
    # Logarithmic differentiation in the formal power series ring.
    v = [1]
    f = j[:]
    f[1] -= c
    for i in range(1, len(f)):
        v.append(-i*f[i]-sum(x*y for x, y in zip(f[1:i], v[:0:-1])))
    return v


def quotient(n, c, mod=None):
    # Independent route, E8/E6 or E6/E4.
    assert c in (0, 1728)
    f = [1] + ([-504*x for x in sigma(5, n)[1:]] if c == 0 else
               [480*x for x in sigma(7, n)[1:]])
    b = [1] + ([240*x for x in sigma(3, n)[1:]] if c == 0 else
               [-504*x for x in sigma(5, n)[1:]])
    v = [1]
    for i in range(1, n+1):
        y = f[i]-sum(x*z for x, z in zip(b[1:i+1], reversed(v)))
        v.append(y if mod is None else y % mod)
    return v


# Integer intervals with scale S and directed rounding.
S = 10**180


@dataclass(frozen=True)
class Box:
    lo: int
    hi: int

    def __post_init__(self):
        assert self.lo <= self.hi

    def __add__(self, b):
        b = box(b)
        return Box(self.lo+b.lo, self.hi+b.hi)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, b):
        return self + (-b)

    def __mul__(self, b):
        if isinstance(b, int):
            return Box(self.lo*b, self.hi*b) if b >= 0 else (-self)*(-b)
        v = [a*c for a in (self.lo, self.hi) for c in (b.lo, b.hi)]
        return Box(min(v)//S, -(-max(v)//S))

    __rmul__ = __mul__

    def __truediv__(self, b):
        assert isinstance(b, int) and b > 0
        return Box(self.lo//b, -(-self.hi//b))

    def inv(self):
        assert self.lo > 0
        return Box(S*S//self.hi, -(-S*S//self.lo))


def box(x):
    return x if isinstance(x, Box) else Box(x*S, x*S)


@cache
def pi():
    def atan(t):
        # Alternating series, with the first omitted term below one grid unit.
        k = 140
        assert t**(2*k+1) > S
        return sum(box((-1)**i)/((2*i+1)*t**(2*i+1))
                   for i in range(k)) + Box(-1, 1)
    return 16*atan(5)-4*atan(239)


def exp_real(x):
    z = x/1024
    assert 0 < z.lo <= z.hi < S
    k = 130
    assert 3*S < factorial(k+1)
    a = box(1)
    for i in range(k, 0, -1):
        a = 1 + (a*z)/i
    a = a + Box(-1, 1)
    for _ in range(10):
        a = a*a
    return a


def cosine(x):
    assert -4*S <= x.lo <= x.hi <= 4*S
    k = 120
    assert S*4**(2*k+2) < factorial(2*k+2)
    z = -x*x
    a = box(1)
    for i in range(k, 0, -1):
        a = 1 + (a*z)/(2*i*(2*i-1))
    return a + Box(-1, 1)


N = 96
JCOEFF = j_series(N)


@cache
def real_J(a, b, c):
    """Enclose Re(j(tau)-744) for a reduced form [a,b,c]."""
    m = isqrt((4*a*c-b*b)*S*S)
    x = exp_real((pi()*Box(m, m+1))/a)
    r = x.inv()
    assert 0 < r.lo and r.hi*200 < S
    z = cosine((pi()*b)/a)
    value = x*z
    h, w = box(1), z
    power = r
    for coeff in JCOEFF[2:]:
        value = value + coeff*(power*w)
        h, w = w, 2*z*w-h
        power = power*r
    # On |q|=1/32, |q*j| < 10^4. Terms q^N and higher remain.
    bound = 10000*32**(N+1)*200*S//(200**N*(200-32))+1
    return value + Box(-bound, bound)


def trace(d, h):
    classes = list(forms(d))
    assert len(classes) == h
    val = sum(real_J(*f) for f in classes)
    rounded = (val.lo+S//2)//S
    assert rounded*S-S//10**50 < val.lo <= val.hi < rounded*S+S//10**50
    return rounded


def local_tests():
    J = j_series(256)
    for d, p, e, m, u, z in ((4, 41, 2, 20, 7, 15), (3, 31, 3, 10, 14, 22)):
        c = CLASS_ONE[d]
        v = kernel(J, c)
        assert v == quotient(256, c)
        assert v[1] % p == 0 and v[2] % p != 0
        assert v[p] % (p*p) == u*p
        tr = trace(d*p*p, m)
        assert v[p] == 2*v[1] + e*tr and tr % (p**3) == z*p*p
        print("D, p, v1, v2 mod p, v_p mod p^2, trace/p^2 mod p",
              -d, p, v[1], v[2] % p, v[p] % (p*p), z)
        print("primitive trace for D =", -d*p*p, "classes", m, "value", tr)
        # All lifts of the residue class modulo p^2.
        for j in range(p):
            assert kernel(J[:p+1], c+p*j)[p] % (p*p) == u*p
        w = quotient(p*p, c, p**3)
        assert w[p] == v[p] % (p**3)
        assert (w[p*p]-w[p]) % (p*p) == 0
        assert (v[p]-v[1]) % (24*p) == 0
        mode = (v[p]-v[1])//(24*p)
        T2mod = ((w[p*p]-2*w[p]+w[1])*pow(e, -1, p**2)) % (p**2)
        assert (mode % p, T2mod) == ((1, p*(p-12)) if p == 41 else (p-1, 8*p))
        print("v_p, v_(p^2) modulo p^3", w[p], w[p*p])
        print("mode modulo p, T_2/p modulo p", mode % p, T2mod//p)


if __name__ == "__main__":
    classify()
    local_tests()
    print("All CM integer and interval tests passed.")
