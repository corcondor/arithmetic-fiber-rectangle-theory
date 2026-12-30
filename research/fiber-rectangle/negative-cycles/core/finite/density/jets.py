"""Exact finite part of the zero-density proof. Python >= 3.11.

Use the two algebraic functions in jets.cert and prove their identities
without truncation. All exponent pairs in the polynomial checks are literal.
No table of conjectured minimal polynomials is assumed correct.
"""
from math import comb
from pathlib import Path

if not __debug__:
    raise RuntimeError("Keep assertions enabled")

P = 11


def clean(a):
    return {e: c % P for e, c in a.items() if c % P}


def add(*args):
    r = {}
    for a in args:
        mul, b = a if isinstance(a, tuple) else (1, a)
        for e, c in b.items():
            r[e] = r.get(e, 0) + mul*c
    return clean(r)


def mul(a, b):
    c = {}
    for (i, j), u in a.items():
        for (k, ell), v in b.items():
            t = (i + k, j + ell)
            c[t] = c.get(t, 0) + u*v
    return clean(c)


def diff(a):
    return clean({(i-1, j): i*v for (i, j), v in a.items() if i})


def euler(a, shift=0):
    return clean({(i, j): (i-shift)*v for (i, j), v in a.items()})


def expand(a, r=0):
    return {(P*i + r, j): v for (i, j), v in a.items()}


def divides(g, f):
    """Lexicographic long division. Every step removes the leading term."""
    left = dict(f)
    a, b = max(g)
    inv = pow(g[a, b], -1, P)
    count = 0
    while left:
        i, j = max(left)
        assert i >= a and j >= b
        coef = left[i, j]*inv % P
        for (u, v), t in g.items():
            w = (u+i-a, v+j-b)
            y = (left.get(w, 0) - coef*t) % P
            if y:
                left[w] = y
            else:
                left.pop(w, None)
        count += 1
    return count


def data(kind):
    out = {}
    for line in Path(__file__).with_name("jets.cert").read_text(encoding="ascii").splitlines():
        tag, name, *row = line.split()
        if tag == kind:
            assert name not in out
            out[name] = clean({(i, j): int(val, P) for i, s in enumerate(row)
                               for j, val in enumerate(s)})
    return out


def algebraic(kind):
    vals = data(kind)
    x = {(1, 0): 1}
    xx = {(2, 0): 1}
    y = {(0, 1): 1}
    g = vals["P"]
    assert (0, 0) not in g and g[0, 1] != 0
    q = expand(vals["Q"])
    assert q[0, 0] == 1
    w, f = (add(*(expand(vals[t+str(i)], i) for i in range(P))) for t in ("w", kind))
    assert (0, 0) not in w and w[1, 0] == 1
    assert expand(vals[kind+"0"]) == mul(q, y)
    q2 = mul(q, q)
    w3 = mul(mul(w, w), w)
    dw = mul(w, diff(w))
    eq = add(mul(q2, add(w, (-1, mul(x, q)))), (-1, mul(w, dw)), (2, mul(mul(x, w), diff(dw))))
    e0 = mul(mul(xx, mul(q2, q)), f)
    if kind == "R":
        eq2 = add(e0, (2, euler(mul(w3, euler(f)), 1)), (-1, mul(q, euler(w3, 1))))
    else:
        assert kind == "T"
        eq2 = add(e0, (2, mul(w3, euler(euler(f, 1), 1))), (-1, mul(q, w3)))
    cert = expand(g)
    print(kind, "exact polynomial divisions", divides(cert, eq), divides(cert, eq2))
    return g


def first_two(a, d):
    z = {}
    for i in range(3):
        for j in range(3):
            c = a.get((i, j), 0)
            for (u, v), val in d.items():
                if u <= i and v <= j and u+v:
                    c -= val*z[i-u, j-v]
            z[i, j] = c*pow(d[0, 0], -1, P) % P
    return z[1, 1], z[2, 2]


def orbit(kind, period):
    g = algebraic(kind)
    d = {(i, i+j-1): c for (i, j), c in g.items()}
    a = clean({(i, i+j): j*c for (i, j), c in g.items()})
    assert all(i >= 0 and j >= 0 for i, j in d)
    power = {(0, 0): 1}
    for _ in range(P-1):
        power = mul(power, d)
    states = []
    for _ in range(period+2):
        states.append(a)
        prod = mul(a, power)
        a = {(i//P, j//P): c for (i, j), c in prod.items() if i % P == j % P == 0}
    assert states[1] == states[period+1]
    print(kind, "state", period+2, "= state 2, all coefficients")
    values = [first_two(b, d) for b in states]
    print(kind, "first coordinates", *(v[0] for v in values))
    print(kind, "second coordinates", *(v[1] for v in values))
    for j, (a, b) in enumerate(zip(values, values[1:]), 1):
        if kind == "R" and j % 2:
            continue
        assert a != b
        assert (a[0] == b[0]) == (j % period == (0 if kind == "R" else 16))
        if a[0] == b[0]:
            print(kind, "second coordinate needed at", j, a, b)
    return values


def w_h(count, p):
    """w = W/x, h = W^3/x^2, using (1/w)-1 = x(2D+1)(D+2)w^2/2."""
    w, inv, sq = [1], [1], [1]
    for i in range(1, count):
        inv.append((2*i-1)*(i+1)*sq[i-1]*pow(2, -1, p) % p)
        w.append(-sum(inv[j]*w[i-j] for j in range(1, i+1)) % p)
        sq.append(sum(w[j]*w[i-j] for j in range(i+1)) % p)
    h = [0]+[sum(w[j]*sq[i-j] for j in range(i+1)) % p for i in range(count)]
    return w, h


def band(c, p, h):
    """Eliminate all rows except the residue of c, retaining two jumps."""
    v = [1]
    jumps = []
    for d in range(1, 2*p+1):
        a = 2*(c+d+1)*sum((c+i)**2*h[d-i]*v[i] for i in range(d)) % p
        if d % p:
            v.append(-a*pow(d, -1, p) % p)
        else:
            jumps.append(a)
            v.append(0)
    return jumps


def original(n):
    """Independent integer recurrence for the original Lie word."""
    g = [0, 1]
    for j in range(2, n+1):
        g.append(-2*j*sum(comb(j-2, i-1)*g[i]*g[j-i]*(i*(j-i)+2*(j-2*i)**2)
                          for i in range(1, j)))
    row = [i**4*g[i] for i in range(n+1)]
    out = [0]
    for r in range(1, n+1):
        out.append(row[r])
        row = [0]*(r+1)+[
            row[i]+4*sum(comb(i-r-1, j-1)*(i-j)*(2*i*i-j*j)*row[i-j]*g[j]
                         for j in range(1, i-r+1))
            for i in range(r+1, n+1)]
    return out


def main():
    val = original(22)
    for p in (5, 11):
        _, h = w_h(2*p, p)
        row = [band(c, p, h) for c in range(1, p)]
        mult = [-4*a % p for a, _ in row]
        print("p", p, "initial", *(x % p for x in val[1:p]), "multipliers", *mult)
        assert all((val[c+p]-mult[c-1]*val[c]) % p == 0 for c in range(1, p))
        if p == 5:
            assert val[1] % p and mult[0]
        else:
            assert {c for c in range(1, p) if val[c+p] % p == 0} == {6, 10}
            assert row[5] == [0, 10]
            print("class 6 successive jump coefficients", *row[5])
    r = orbit("R", 10)
    t = orbit("T", 20)
    print("All polynomial, recurrence and period checks passed.")
    return r, t


if __name__ == "__main__":
    main()
