"""The integer bracket modulo odd powers, computed by a reversed row.

No p-adic divisions are used.  Factorial ratios are short products.
The second computation applies the defining operator in forward order.
"""
P = 41


def data(n, mod):
    w = [0]*(n+2)
    v, k, beta, square = (w.copy() for _ in range(4))
    w[1] = 1
    half = pow(2, -1, mod)
    for i in range(1, n+1):
        w[i] = (w[i]+sum((1-2*j)*v[j]*w[i-j] for j in range(1, i))) % mod
        square[i+1] = sum(w[j]*w[i+1-j] for j in range(1, i+1)) % mod
        v[i] = (i+1)*square[i+1]*half % mod
        k[i] = sum(w[j]*square[i+2-j] for j in range(1, i+1)) % mod
        beta[i] = sum(j*v[j]*square[i+2-j]-half*v[j]*v[i+1-j]
                      for j in range(1, i+1)) % mod
    return k, beta, w, v


def reverse(m, mod, k, beta):
    z = [1]
    for i in range(1, m+1):
        prod, s = 1, 0
        a = k if i < m else beta
        for j in range(i-1, -1, -1):
            s += prod*z[j]*a[i-j]
            prod = prod*j % mod
            if not prod:
                break
        d = m-i
        z.append(2*d*d*(d+1)*s % mod)
    return pow(4, m-1, mod)*(m+1)*s % mod


def forward(n, mod):
    k, _, w, b = data(n, mod)
    for _ in range(2):
        b = [0]+[sum(i*b[i]*w[j+1-i] for i in range(1, j+1)) % mod
                 for j in range(1, n+1)]
    out = [0]
    for j in range(1, n+1):
        out.append(b[j])
        for i in range(n, j, -1):
            t = sum(k[i-h]*h*h*b[h] for h in range(j, i))
            b[i] = 4*((i-j)*b[i]+2*(i+1)*t) % mod
    return out


def segments(verbose=False):
    p, mod = P, P**2
    L = forward(3*p, mod)
    K, B, _, _ = data(3*p, mod)
    for m in range(1, 3*p+1):
        assert L[m] == reverse(m, mod, K, B), m
    assert L[1:4] == [1, (-36) % mod, 1728 % mod]
    rows = []
    if verbose:
        print("r L_r mu omega U0 U1 U2 a b w V legendre(r)")
    for r in range(1, p-1):
        x = L[r] % p
        mu = L[r+p]*pow(x, -1, p) % p
        assert L[r+2*p] % p == x*mu**2 % p
        eps = 1 if pow(r, (p-1)//2, p) == 1 else -1
        if not mu:
            assert r in (22, 38)
            if verbose:
                print(r, x, mu, "- - - - - - - -", eps)
            rows.append((r, x, 0, 0, None, None, None, None, eps))
            continue
        omega = pow(mu, p, mod)
        z = [L[r+p*j]*pow(omega, -j, mod) % mod for j in range(3)]
        assert all(t % p == x for t in z)
        a = ((z[0]+z[2]-2*z[1])//p)*pow(2, -1, p) % p
        b = ((z[1]-z[0])//p-a) % p
        if not a:
            assert (r, b) == (26, 39)
            w, v = None, None
        else:
            w = -b*pow(2*a, -1, p) % p
            v = (z[0]+p*(a*w*w+b*w)) % mod
        if verbose:
            print(r, x, mu, omega, *z, a, b, w, v, eps)
        rows.append((r, x, mu, omega, a, b, w, v, eps))
    return rows


def critical(rows):
    # Only two different r have critical values coincident modulo p^2
    # after a phase in the marked prime problem.
    p, mod = P, P**3
    k, beta, _, _ = data(15+28*p, mod)
    out = {}
    for r, x, mu, _, a, b, w, v, _ in rows:
        if r not in (15, 27):
            continue
        s = 12 if r == 15 else 4
        omega = pow(mu, p*p, mod)
        y = reverse(r+w*p, mod, k, beta)
        u = y*pow(omega, s-w, mod) % mod
        assert (u-pow(omega, s, mod)*v) % (p*p) == 0
        assert u % (p*p) == 914
        out[r] = u
    return out


if __name__ == "__main__":
    result = segments(True)
    print("checked both recursions through", 3*P)
    print("collision at 914 lifted one digit:", critical(result))
