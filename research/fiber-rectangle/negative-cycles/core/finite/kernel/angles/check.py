"""11-adic parameter multiplicities. Exact degree certificates, Python 3.10+."""
from pathlib import Path
from math import comb
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")
base = Path(__file__).resolve().parent
sys.path.insert(0, str(base.parent / "eleven"))
from check import load, Poly, polynomial, TABLES, V_TABLE, diagonal
from lift import ordinary, convolution

p = 11


def product(a, b, n):
    return convolution(a, b, p)[:n]


def bounded(poly, a, b):
    assert all(0 <= i <= a and 0 <= j <= b for i, j in poly.t)


def powers(y):
    n = len(y)
    ans = [[1]+[0]*(n-1)]
    for _ in range(12):
        ans.append(product(ans[-1], y, n))
    return ans


def evaluate(poly, table):
    n = len(table[0])
    out = [0]*n
    for (a, b), v in poly.t.items():
        for j in range(a, n):
            out[j] += v*table[b][j-a]
    return [u % p for u in out]


def jets(n):
    # W/x = (K/x) * g^2 where g=(K/x)^(-1/3).
    B, cube = ordinary(n, p)
    g = [1]
    while len(g) < n:
        k = min(n, 2*len(g))
        r = product(product(g, g, k), g, k)
        t = product(cube[:k], r, k)
        g = product(g, [4*(4*int(i == 0)-v) % p for i, v in enumerate(t)], k)
    w = product(cube, product(g, g, n), n)
    ww = product(w, w, n)
    assert product(w, ww, n) == cube
    V = [0] + [(i+1)*6*v % p for i, v in enumerate(ww, 1)]
    K = [0]+cube
    U = [K[:], [0]*(n+1), [0]*(n+1)]

    def solve(l, r):
        if r == l+1:
            return
        m = (l+r)//2
        solve(l, m)
        for j in range(3):
            terms = [2*(i+1)*((U[j-1][i] if j else 0)-(i+1)*U[j][i]) % p
                     for i in range(l, m)]
            a = product(K[:r-l], terms, r-l)
            for i in range(m, r):
                U[j][i] = (U[j][i]+a[i-l]) % p
        solve(m, r)

    solve(1, n+1)
    return [0]+B, U, V


def certify_u(B, U):
    data = load()
    bounded(data["P"], 5, 12)
    for k in ["Q"]+["R"+str(j) for j in range(p)]:
        bounded(data[k], 4, 11)
    n = 601
    # C=(2D+3)B/5, so C at multiples of 11 yields this branch.
    Y = [5*v % p for v in B[::p][:n]]
    table = powers(Y)
    assert not any(evaluate(data["P"], table))
    assert data["P"].t[0, 1] and Y[0] == 0
    rows = (base / "coefficients.cert").read_text().splitlines()
    assert len(rows) == 36
    for j in range(3):
        polys = [polynomial(s) for s in rows[12*j:12*j+12]]
        for a in polys:
            bounded(a, 5, 11)
        Q, *R = [evaluate(a, table) for a in polys]
        assert Q[0]
        for i in range(p):
            assert product(Q, U[j][i::p][:n], n) == R[i]
    assert n > 12*25+5*55
    print("U0,U1,U2: 33 identities, resultant bound 575, precision", n)


def shift(P, c):
    # y=X(c+z). Divide by the largest common power of X.
    terms = {}
    for (i, j), v in P.t.items():
        for k in range(j+1):
            a = i+j, k
            terms[a] = (terms.get(a, 0)+v*comb(j, k)*c**(j-k)) % p
    e = min(i for (i, j), v in terms.items() if v)
    return Poly({(i-e, j):v for (i, j), v in terms.items() if v})


def orbit(P, prefix, translated):
    c = prefix[1]
    if translated:
        P = shift(P, c)
    assert (0, 0) not in P.t and P.t[0, 1]
    D = Poly({(i, i+j-1):v for (i, j), v in P.t.items()})
    A = Poly({(i, i+j):j*v for (i, j), v in P.t.items()})
    if translated:
        A = Poly({(1, 1):1})*(A+c*D)
    E = D
    for _ in range(p-2):
        E = E*D
    states = [None]
    for h in range(1, 23):
        if h == 2:
            second = A.t
        if h == 22:
            assert second == A.t
            break
        states.append(diagonal(A, D, 10))
        # Exact Cartier extraction from A * D^10, ignoring no term on the lattice.
        a, b = [(max(k[i] for k in A.t)+max(k[i] for k in E.t))//p for i in (0, 1)]
        A = Poly({(i, j):sum(v*E.t.get((p*i-k, p*j-l), 0)
                              for (k, l), v in A.t.items())
                  for i in range(a+1) for j in range(b+1)})
    assert states[1] == prefix[:11]
    return lambda h: states[1 if h == 1 else 2+(h-2) % 20]


def projections(U, V, n):
    R = [10]+V[1:]
    Y = [(i-1)*v % p for i, v in enumerate(product(R, R, n+1))]
    values = [U[0][::p], V[::p]]
    for i in (1, 2):
        a = [(u-v) % p for u, v in zip(U[i][::p], U[i-1][::p])]
        # Store J=A+Y U_{i-1}. The required F is 2A-J, not J.
        j = [(u+v) % p for u, v in zip(a, product(Y, U[i-1], n+1)[::p])]
        values.extend([a, j])
    rows = [TABLES[-1], V_TABLE]+(base / "projections.cert").read_text().splitlines()
    assert len(rows) == len(values) == 6
    out = []
    for name, t, y in zip(["U", "V", "A1", "J1", "A2", "J2"], rows, values):
        P = polynomial(t)
        if len(out) >= 2:
            bounded(P, 12, 12)
            assert len(y) > 12*(12+12*20)+5*12*44
            assert not any(evaluate(P, powers(y)))
        out.append(orbit(P, y, len(out) >= 2))
        print(name, "initial", y[1], "Cartier states 2 and 22 equal")
    return out


def digits(orbits, h, d):
    u, v, a, j, b, l = [g(h) for g in orbits]
    A = [u, a, b]
    F = [[(x-6*y) % p for x,y in zip(u,v)],
         [(2*x-y) % p for x,y in zip(a,j)],
         [(2*x-y) % p for x,y in zip(b,l)]]
    e = [[1], [0], [0]]
    for i in range(1, d):
        for r in range(3):
            e[r].append(sum(2*d*A[t][k]*e[r-t][i-k]*pow(i, -1, p)
                            for t in range(r+1) for k in range(1, i+1)) % p)
    return [sum(F[t][i]*e[r-t][d-i] for t in range(r+1)
                for i in range(1, d+1)) % p for r in range(3)]


if __name__ == "__main__":
    n = 11*5664
    B, U, V = jets(n)
    certify_u(B, U)
    orbits = projections(U, V, n)
    rows = []
    for h in range(1, 22):
        u, w = orbits[0](h), orbits[0](h+1)
        data = [digits(orbits, h, d) for d in range(1, 11)]
        if u[1] == w[1]:
            assert h == 16 and (w[2]-u[2]) % 11 == 8
            assert all(t[0] for t in data)
            assert orbits[2](h+1)[1] == 8
            print("16  k=2, A1 at level 17 =", orbits[2](h+1)[1])
        else:
            assert h != 16
        row = [(d, s, t[s]) for d, t in enumerate(data, 1) if not t[0]
               for s in [next(i for i in range(1, 3) if t[i])]]
        rows.append(row)
        if row:
            print(h, "(digit, first nonzero order, residue)", row)
    assert rows[0] == rows[20]
    assert [(h,d,c) for h,row in enumerate(rows,1) for d,s,c in row if s>1] == [(6,1,7)]
    print("multiplicity at alpha=0 at most two for all 11 | m+1")

    # Independent alpha-jet from the original operator, no x beta simplification.
    from math import factorial
    for d in (2, 8):
        m = 11*d-1
        modulus = p**(d+1)
        b, K = ordinary(m, modulus)
        a = [b, [0]*m, [0]*m]
        for j in range(1,m):
            nxt = []
            for r in range(3):
                t = [i*(i*a[r][i-1]+(a[r-1][i-1] if r else 0)) % modulus
                     for i in range(1,m+1)]
                c = [0]+convolution(t,K,modulus)
                nxt.append([((i-j)*a[r][i-1]+2*(i+1)*c[i-1]) % modulus
                            for i in range(1,m+1)])
            a = nxt
        den = (m+1)*factorial(m-1)
        assert all(row[-1] % p**d == 0 for row in a)
        direct = [row[-1]//p**d*pow(den//p**d,-1,p) % p for row in a]
        assert direct == digits(orbits,1,d)
        print("original operator, m =",m,"coefficients 0..2",direct)
