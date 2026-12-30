"""Two ways to test all 120 progressions with v_11(n(n+1))=1.

The reference path follows the original moving denominators. The faster
mod-11 computation uses only four fixed series and an ordinary convolution.
Run with assertions enabled. No third-party packages are required.
"""
from math import factorial

from jets import P, original, w_h

if not __debug__:
    raise RuntimeError("Keep assertions enabled")

P2 = P*P


def series(limit):
    """Use the equation for W, then differentiate before reduction."""
    w, h = w_h(limit, P2)

    def step(u):
        # (W d/dx)u = (W/x) D u
        du = [i*x % P2 for i, x in enumerate(u)]
        return [sum(w[j-i]*du[i] for i in range(1, j+1)) % P2
                for j in range(limit+1)]

    v = step([0] + w)
    vv = step(v)
    seed = step(vv)
    half = pow(2, -1, P2)
    beta = [0]
    for j in range(1, limit+1):
        # beta = (W (W d/dx)V - V^2/2)/x
        beta.append(sum(w[j-i]*vv[i] - half*v[j+1-i]*v[i]
                        for i in range(1, j+1)) % P2)
        assert (j+1)*beta[j] % P2 == seed[j]
    return h, seed, beta


def fixed(h, seed, beta, limit):
    """Coefficients of the two jumps and the two right sides mod 11."""
    r, t, c, u = [0], [0], [0], [0]
    for j in range(1, limit+1):
        er = et = ec = eu = 0
        for i in range(1, j):
            v = h[j-i]
            er += v*i*r[i]
            et += v*(i-1)**2*t[i]
            ec += v*i*c[i]
            eu += v*i*i*u[i]
        r.append((j+1)*(h[j] - 2*er) % P)
        t.append((h[j] - 2*et) % P)
        c.append((seed[j] - 2*(j+1)*ec) % P)
        u.append((beta[j] - 2*eu) % P)
    return r, t, c, u


def leading(jump, source, scale):
    """r! [z^r] source(z) exp(sum scale * jump_i z^i/i), r < p."""
    exp = [1]
    ans = []
    for r in range(len(source)):
        if r:
            x = sum(jump[i]*exp[r-i] for i in range(1, r+1))
            exp.append(scale*x*pow(r, -1, P) % P)
        ans.append(factorial(r)*sum(source[i]*exp[r-i] for i in range(r+1)) % P)
    return ans


def moving(h, source, kind, b, r, q, lift):
    """Original triangular row, normalized with p^q q! / lift^q.

    Work modulo 121. At a denominator with a residual factor p, multiply
    the entire previously stored row and the source scale by that factor.
    The new entry uses the cancelled quotient and the pre-change scale.
    """
    assert 0 <= q <= 2
    plus = kind == "R"
    step, c = (P2, P*b) if plus else (P, P-1)
    n = c + step*(r+P*q)
    paths = [0]
    lost = 0
    for j in range(1, n+1):
        acc = sum(h[j-i]*paths[i] for i in range(1, j))
        z = (source[j]*P**lost + 2*(j+1 if plus else 1)*acc) % P2
        if j == n:
            assert lost == q
            return z*factorial(q)*pow(lift, -q, P2) % P2
        num = j*j*(1 if plus else j+1)
        den = n-j
        while den % P == 0 and num % P == 0:
            num //= P
            den //= P
        if den % P == 0:
            paths = [t*P % P2 for t in paths]
            lost += 1
            den //= P
        assert den % P
        paths.append(z*num*pow(den, -1, P2) % P2)
    raise AssertionError("unreachable")


def divided(num, den):
    while den % P == 0:
        assert num % P == 0
        num //= P
        den //= P
    return num*pow(den, -1, P2) % P2


def main():
    h, seed, beta = series(P2*3*P-1)
    jumps, adj, source, other = fixed(h, seed, beta, P*P2)
    alpha = (jumps[P*P2]-jumps[P2]) % P
    delta = (adj[P2]-adj[P]) % P
    assert (alpha, delta) == (5, 6)
    print("R and T differences", alpha, delta)
    cases = []
    for b in range(1, P):
        row = leading(jumps[::P2], source[P*b::P2][:P], 2*b*b)
        assert len(row) == P
        print("R", b, "factorial times head", *row)
        cases.extend(("R", b, r, 2*b*b*alpha % P, t) for r, t in enumerate(row))
    row = [leading(adj[::P], other[P-1::P][:r+1], 2*(r+1))[-1]
           for r in range(P-1)]
    print("T factorial times head", *row)
    cases.extend(("T", 1, r, 2*(r+1)*delta % P, t) for r, t in enumerate(row))

    words = original(150)
    counts = {"R": [0, 0, 0], "T": [0, 0, 0]}
    small = 0
    for kind, b, r, lift, t in cases:
        values = []
        for q in range(1 if t else 3):
            x = moving(h, seed if kind == "R" else beta, kind, b, r, q, lift)
            values.append(x)
            n = P*b+P2*(r+P*q) if kind == "R" else P*(r+1+P*q)-1
            if n < len(words):
                den = 4**(n-1)*factorial(n-1)*lift**q
                if kind == "T":
                    den *= n+1
                assert x == divided(words[n]*P**q*factorial(q), den)
                small += 1
        assert factorial(r)*values[0] % P == t
        if t:
            counts[kind][0] += 1
            continue
        x, y, z = values
        assert (z-2*y+x) % P2 == 0 and x % P == y % P == 0
        u, v = x//P, (y-x)//P % P
        assert u or v
        root = -u*pow(v, -1, P) % P if v else "none"
        counts[kind][1+int(bool(v))] += 1
        print(kind, b, r, "lift", lift, "samples", *values,
              "affine", u, v, "root", root)
    assert len(cases) == 120
    assert counts == {"R": [101, 1, 8], "T": [8, 1, 1]}
    print("All 120 moving heads agree, comparisons with the integer recurrence", small)
    print("unit, constant after division, linear after division", counts)
    for r in range(2):
        vals = []
        for q in range(6):
            n = 6+P*(r+2*q)
            val = divided(words[n]*P**q*factorial(q), 4**(n-1)*factorial(n-1)*5**q)
            assert val % P == ((5+2*q) % P if r else 1)
            vals.append(val % P)
        print("class 6 parity", r, "first six values mod 11", *vals)
    print("At most 1 + 8 + 1 = 10 integer zeros outside 0,-1 mod 121.")


if __name__ == "__main__":
    main()
