"""Exact differential symbol and polynomial checks, Python 3.10+."""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, gcd

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def add(*pairs):
    out = {}
    for c, p in pairs:
        for k, a in p.items():
            out[k] = out.get(k, 0) + c * a
    return {k: a for k, a in out.items() if a}


def attach(p, bit):
    return {(*idx, m | bit): a for (*idx, m), a in p.items()}


def extract(p, bit):
    return {(*idx, m ^ bit): a for (*idx, m), a in p.items() if m & bit}


def phi(word, u, seed, bracket, bit=1):
    """The last tuple component is a bit mask of square-zero variables."""
    if isinstance(word, int):
        return seed(word, u)
    F, G = word[-2:]
    def apply(W, v):
        return phi(W, v, seed, bracket, bit << 1)
    f, g = apply(F, u), apply(G, u)
    if len(word) == 3:
        return bracket(f, g)
    def deriv(W, h):
        shifted = add((1, u), (1, attach(bracket(h, u), bit)))
        return extract(apply(W, shifted), bit)
    return add((1, deriv(G, f)), (-1, deriv(F, g)), (1, bracket(g, f)))


def stats(word):
    if isinstance(word, int):
        return word, 1
    a, b = map(stats, word[-2:])
    return a[0] + b[0], a[1] + b[1]


@lru_cache(None)
def X(n):
    if n == 1:
        return Q(1)
    return sum(X(i)*X(n-i)*(i-2*(n-i))*(n-i)**2
               for i in range(1, n)) / (n-1)


def symbol(word, N):
    w, d = stats(word)
    def seed(b, u):
        return {(i, r+b-1, m): a*i**(b-1) for (i, r, m), a in u.items()}
    def J(u, v):
        p = {}
        for (i, r, m), a in u.items():
            for (j, t, n), b in v.items():
                if m & n or i+j > N:
                    continue
                k = i+j, r+t, m | n
                p[k] = p.get(k, 0) + a*b*Q(i*(t-2)-j*(r-2), 2)
        return {k: a for k, a in p.items() if a}
    f = phi(word, {(i, -2, 0): X(i) for i in range(1, N+1)}, seed, J)
    assert all(r == w-3*d and i >= d and m == 0 for i, r, m in f)
    return [f.get((i, w-3*d, 0), 0) for i in range(N+1)]


def direct(word, phi=phi, stats=stats):
    """Evaluate on the Y-grid with matrices of truncated polynomials."""
    _, d = stats(word)
    @lru_cache(None)
    def gap(i, j, b):
        if b == 0:
            return [1]+[0]*(d-1)
        c = [comb(2*t,t)//(t+1)*(j**(t+1)-i**(t+1)) for t in range(d)]
        a = gap(i, j, b-1)
        return [sum(c[t]*a[h-t] for t in range(h+1)) for h in range(d)]
    def seed(b, u):
        p = {}
        for (i, j, q, m), a in u.items():
            for t, c in enumerate(gap(i, j, b-1)[:d-q]):
                k = i, j, q+t, m
                p[k] = p.get(k, 0) + a*c
        return {k: a for k, a in p.items() if a}
    def mul(u, v):
        p = {}
        for (i, j, q, m), a in u.items():
            for (k, h, t, n), b in v.items():
                if j != k or m & n or q+t >= d:
                    continue
                key = i, h, q+t, m | n
                p[key] = p.get(key, 0) + a*b
        return p
    def bracket(u, v):
        return add((1, mul(u, v)), (-1, mul(v, u)))
    f = phi(word, {(i, i+1, 0, 0): 1 for i in range(d)}, seed, bracket)
    assert all(q == d-1 and i == 0 and j == d and m == 0
               for i, j, q, m in f)
    return f.get((0, d, d-1, 0), 0)


def laurent(word, phi=phi, stats=stats):
    """Return Q_F as { (exponent of x, v, z): coefficient }."""
    def D(u):
        p = {}
        for (i, j, k, r, m), c in u.items():
            for coeff, a, b, e in [(i, i-1,j+1,k), (j, i,j-1,k+1),
                                     (Q(k,2), i,j,k-1),
                                     (-Q(k,2), i-1,j+1,k-1),
                                     (Q(k,2), i-1,j+1,k)]:
                key = a,b,e,r,m
                p[key] = p.get(key, 0) + coeff * c
        return {key: a for key, a in p.items() if a}
    def seed(b, u):
        for _ in range(b-1):
            u = D(u)
        return {(i,j,k,r+b-1,m): a for (i,j,k,r,m), a in u.items()}
    def left(u,v):
        p = {}
        for (i,j,k,r,m), a in D(u).items():
            for (l,e,h,t,n), b in v.items():
                if m & n:
                    continue
                key = i+l,j+e,k+h,r+t,m|n
                p[key] = p.get(key, 0) + a*b*Q(t-2,2)
        return p
    def J(u,v):
        return add((1,left(u,v)),(-1,left(v,u)))
    out = phi(word, {(1,0,0,-2,0): 1}, seed, J)
    w,d = stats(word)
    assert all(r==w-3*d and m==0 and i>=1-w and i+j+k<=d
               for i,j,k,r,m in out)
    return {(i,j,k): c for (i,j,k,_,_), c in out.items()}


def specialize(p, N):
    """Substitute X,V_1,V_2 in a finite Laurent polynomial."""
    J = N + max([0]+[-i for i,_,_ in p])
    def mul(f,g):
        return [sum(f[i]*g[n-i] for i in range(n+1)) for n in range(J+1)]
    units = [[(i+1)**h * X(i+1) for i in range(J+1)] for h in range(3)]
    inv = [1]
    for n in range(1, J+1):
        inv.append(-sum(inv[n-i]*units[0][i] for i in range(1,n+1)))
    @lru_cache(None)
    def power(h,a):
        if a == 0:
            return [1]+[0]*J
        if a < 0:
            assert h == 0
            return mul(inv, power(h,a+1))
        return mul(units[h],power(h,a-1))
    out = [0]*(N+1)
    for (i,j,k), c in p.items():
        term = mul(mul(power(0,i),power(1,j)),power(2,k))
        for n in range(max(0,i+j+k),N+1):
            out[n] += term[n-i-j-k]*c
    return out


def test(word):
    w, d = stats(word)
    N = d + 4
    S = symbol(word, N)
    assert S == specialize(laurent(word), N)
    assert direct(word) == 4**(d-1)*S[d]
    R = w-3*d
    def calc(j):
        return (j-d)*S[j] + sum(
            S[i]*X(j-i)*i*(2*i*i + (3+Q(R,2))*i*(j-i) + (R-1)*(j-i)**2)
            for i in range(1, j))
    assert symbol((3, word), N) == [calc(j) for j in range(N+1)]


if __name__ == "__main__":
    words = [3, 5, 7, (3,3), (3,5), (3,7), (5,7), (7,5), (3,11), (5,9),
             (3,(3,5)), ((7,3),5), (5,(7,9)), ((3,5),(7,9)),
             ((5,(7,3)),3), (3,(3,(3,5))), (3,(3,(3,(3,5)))),
             (0,1,2), (0,(0,2,3),5), (3,(0,1,7)), ((0,3,5),(0,1,6))]
    for word in words:
        test(word)
    print("grid agreement, Laurent reduction and P_R recurrence:", len(words), "words")
    F, G = (3,11), (5,9)
    a, b = direct(F), direct(G)
    m, n = b//gcd(a,b), -a//gcd(a,b)
    print("L_F, L_G =", a, b)
    print("kernel coordinates =", m, n)
    vals = []
    for i in range(3):
        vals.append(m*direct(F)+n*direct(G))
        F, G = (3,F), (3,G)
    assert vals[0] == 0 and vals[1] != 0
    print("evaluations at depths 2,3,4 =", vals)
    assert not laurent((0,5,(3,5)))
    for word in [5, 7, 9, (3,5), (3,7), (3,(3,5))]:
        w,d = stats(word)
        assert min(i for i,j,k in laurent(word)) == -(w-3*d+2*(d-1))
    print("top pole orders and permanent ordinary kernel checked")
