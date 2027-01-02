"""Exact arithmetic checks for the elliptic family in tower.md. Python >= 3.9."""
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import comb, factorial, prod


@cache
def ell(d):
    if d == 1:
        return 1
    return -2*d*sum(comb(d-2, k-1)*ell(k)*ell(d-k)*(k*(d-k)+2*(2*k-d)**2)
                    for k in range(1, d))


def centre(d):
    if d == 1:
        return 1
    if d % 2:
        return 0
    k = d//2
    return -4*k**3 * comb(d-2, k-1)*ell(k)**2


def lead(r, d, g):
    return comb(r-1, d-1)*4**(r-d)*g(d)*prod(t*(t+2) for t in range(d, r))


def functional(r, q, L):
    h = 4*r+2*q-2
    return Fraction(-h*(h-2)*factorial(r)*L, r+1)


def family(R):
    """Interval recurrence of ../fourth/intervals.md over sums d^(2q) A_d(q-2)."""
    # prev[p][d][k] is the coefficient of d^(2q) (q-2)^k in h_{n-1,p}.
    prev = [{p+1: [ell(p+1)]} for p in range(R)]
    for n in range(2, R+1):
        current = []
        for p in range(R+1-n):
            m = n+p
            row = {d: a.copy() for d, a in prev[p+1].items()}
            for j in range(p+1):
                i, l = n-1+j, p+1-j
                fac = 4*comb(p, j)*ell(l)
                c0 = fac*i*(2*m*m-l*l)
                c1 = fac*l*(m*m-l*l)
                for d, arr in prev[j].items():
                    if d not in row:
                        row[d] = [0]*(m+1-d)
                    target = row[d]
                    for k, a in enumerate(arr):
                        target[k] += c0*a
                        target[k+1] += c1*a
            current.append(row)
        prev = current
        for d in range(1, n+1):
            assert len(prev[0][d]) == n+1-d
            assert prev[0][d][-1] == lead(n, d, ell)
        yield n, prev[0]


def evaluate(row, q, bound=False):
    def part(d):
        result = 0
        for v in reversed(row[d]):
            result = (q-2)*result + (abs(v) if bound else v)
        return result
    return sum(part(d)*d**(2*q) for d in row if not bound or d < len(row))


def certificate(r, row):
    """Strict dominance of the highest base at q >= Q. Check all earlier q."""
    Q = r+2
    while not (all((Q-1)**(r-d)*d**2 < (Q-2)**(r-d)*r**2 for d in range(1, r))
               and evaluate(row, Q, True) < abs(ell(r))*r**(2*Q)):
        Q *= 2
    changes, zeros, last = [], [], 0
    for q in range(2, Q+1):
        z = evaluate(row, q)
        if not z:
            zeros.append(q)
        else:
            if z*last < 0:
                changes.append(q)
            last = z
    assert last*ell(r) > 0
    return Q, zeros, changes


def gridcheck(r, row):
    """Independent direct grid computation in Z[x]/x^r."""
    K = r+1
    one = (1,)+(0,)*(r-1)

    def mul(*arr):
        a = arr[0]
        for b in arr[1:]:
            c = [0]*r
            for i, ai in enumerate(a):
                if ai:
                    for j in range(r-i):
                        c[i+j] += ai*b[j]
            a = tuple(c)
        return a

    def sub(a, b):
        return tuple(x-y for x, y in zip(a, b))

    def scale(k, a):
        return tuple(k*x for x in a)

    def total(arr):
        a = [0]*r
        for b in arr:
            for k, x in enumerate(b):
                a[k] += x
        return tuple(a)

    @cache
    def A(i):
        v = [i]
        for s in range(1, r):
            v.append(-K*v[-1]+sum(v[t]*v[s-1-t] for t in range(s)))
        return tuple(v)

    @cache
    def gap(i, j):
        z = sub(A(j), A(i))
        return mul(z, z)

    @cache
    def H(i, m):
        if m == 1:
            return one
        return total(scale(comb(m-2, k-1),
                           mul(sub(gap(i, (i+k)%K), gap((i+k)%K, (i+m)%K)),
                               H(i, k), H((i+k)%K, m-k))) for k in range(1, m))

    @cache
    def cyclic(v, q):
        if len(v) == 2:
            return mul(*([gap(*v)]*q))
        return total(mul(sub(gap(v[i-1], j), gap(j, v[(i+1)%len(v)])),
                         cyclic(v[:i]+v[i+1:], q)) for i, j in enumerate(v))

    def triple(i, j, k):
        a, b, c = j-i, k-j, K+i-k
        weight = scale(comb(r-2, a-1)*comb(r-1-a, b-1), mul(H(i,a), H(j,b), H(k,c)))
        u, v = sub(A(j), A(i)), sub(A(k), A(j))
        D = total([gap(i,j), mul(u,v), gap(j,k)])
        V = mul(u, v, sub(A(k), A(i)))
        phi = mul(V, sub(u,v), total([u,u,v]), total([u,v,v]))
        cm = (256*D[0]**3 == 1728*V[0]**2)
        assert cm == (a == b)
        d2, v2 = mul(D,D), mul(V,V)
        # denominator 1 - 2Dt + D^2 t^2 - (256D^3/J) t^3
        old = [(0,)*r, (0,)*r, mul(weight,phi)]
        for q in range(2, 9):
            yield cm, old[-1]
            old.append(total([scale(2,mul(D,old[-1])), scale(-1,mul(d2,old[-2])),
                              mul(v2,old[-3])]))

    all_v = tuple(range(K))
    triples = [list(triple(*I)) for I in combinations(all_v, 3)]
    CM, non = [], []
    for q, terms in enumerate(zip(*triples), 2):
        full = total(a for cm, a in terms)
        assert full == cyclic(all_v, q)
        assert full == (0,)*(r-1)+(evaluate(row, q),)
        CM.append(sum(a[-1] for cm, a in terms if cm))
        non.append(full[-1]-CM[-1])

    # Obtain all top pole coefficients of the equal-spacing part by extracting
    # [x^(r-1)] of the edge terms in the binomial expansion of Q^q.
    top = [0]*(r+1)
    for i, j, k in combinations(all_v, 3):
        if 2*j != i+k:
            continue
        s, c = j-i, K+i-k
        W = scale(comb(r-2, s-1)*comb(r-1-s, s-1), mul(H(i,s), H(j,s), H(k,c)))
        X, Y, Z = gap(i,j), gap(j,k), gap(i,k)
        for d, coeff, sq in [(s, sub(Y,Z), X), (s, sub(Z,X), Y), (2*s, sub(X,Y), Z)]:
            delta = sub(sq, scale(d*d, one))
            top[d] += mul(W, coeff, *([delta]*(r-d)))[-1]
    for d in range(1, r+1):
        base = lead(r,d,centre)*factorial(r-d)*d**(2*(r-d))
        assert (r-1)*top[d] == (d-1 if d > 1 else r-1)*base
    return CM, non


def transfer(r):
    """U[r,d], coefficients in z = q-2, from a backward traversal of the crossed edge."""
    U = {r: [1]}
    for d in range(r-1, 0, -1):
        m = r-d
        a = [0]*(m+1)
        for l in range(1, m+1):
            f = 4*d*comb(m-1, l-1)*ell(l)
            c0, c1 = f*(2*(d+l)**2-l*l), f*l*(d+2*l)
            for k, x in enumerate(U[d+l]):
                a[k] += c0*x
                a[k+1] += c1*x
        assert a[-1] == prod(4*i*(i+2) for i in range(d, r))
        U[d] = a
    return U


def square_part(r, U, q):
    def term(s):
        a = comb(r-2, s-1)*comb(r-s-1, s-1)*ell(s)**2*s**(2*q+3)
        return a*sum(c*(q-2)**k for k, c in enumerate(U[2*s]))
    return (12*q+4-4**(q+1))*sum(term(s) for s in range(1, r//2+1))


def main(R=64):
    if not __debug__:
        raise RuntimeError("Run without -O")
    small = dict(family(20))
    print("Integers only. Coefficients in increasing powers of q-2.")
    print("r  Q  #zeros  #sign changes  sign of L(2)  sign beyond Q")
    table = []
    for r in range(2, R+1):
        U = transfer(r)
        assert all(min(U[d]) > 0 for d in range(2, r+1))
        row = {d:[comb(r-1,d-1)*ell(d)*v for v in U[d]] for d in U}
        if r in small:
            assert row == small[r]
        if r <= 9:
            cm, non = gridcheck(r, row)
            assert cm == [square_part(r, U, q) for q in range(2,9)]
            for q in [2, 3, 5]:
                L = evaluate(row, q)
                table.append((r, q, 4*r+2*q-2, cm[q-2], non[q-2], L, functional(r,q,L)))
        if r <= 5:
            print('P',r,row)
        Q, zeros, changes = certificate(r, row)
        assert not zeros
        def sign(n):
            return '+' if n > 0 else '-'
        print(r, Q, len(zeros), len(changes), sign(evaluate(row,2)), sign(ell(r)))
    print("All q>=2: no zeros, all square-CM parts negative, 2<=r<=",R)
    print("Interval recurrence checks: r=2..20, all polynomials")
    print("Direct cyclic vs triple vs pair: r=2..9, q=2..8")
    print("r q h square-CM other total motivic")
    for t in table:
        print(*t)


if __name__ == '__main__':
    main()
