"""Forward products and a distribution check independent of square laws.

All arrays use exact integers. Packing coefficients in base 2^56 allows
the built-in integer multiplier to perform each truncated convolution.
"""
from fractions import Fraction

P = 41
Q = P**3
N = P*P-1


def initial():
    half = pow(2, -1, Q)
    w, v, w2, k = [[0]*(N+3) for _ in range(4)]
    w[1] = 1
    for d in range(1, N+1):
        w[d] = (w[d]+sum(w[d-i]*(1-2*i)*v[i] for i in range(1, d))) % Q
        w2[d+1] = sum(w[i]*w[d+1-i] for i in range(1, d+1)) % Q
        v[d] = w2[d+1]*(d+1)*half % Q
        k[d] = sum(w[i]*w2[d+2-i] for i in range(1, d+1)) % Q
    z = w
    for _ in range(3):
        z = [0]+[sum(w[i+1-h]*h*z[h] for h in range(1, i+1)) % Q
                 for i in range(1, N+1)]
    return k, z


def forward():
    k, z = initial()
    assert (N+1)*(Q-1)**2 < 2**56
    def pack(digits):
        return int.from_bytes(b''.join(i.to_bytes(7, 'little') for i in digits), 'little')

    row = [0]
    K = pack(k[:N])
    for j in range(1, N+1):
        row.append(z[j])
        n = N-j+1
        if n == 1:
            break
        w = pack(i*i*z[i] % Q for i in range(j, N+1))
        b = (1 << (56*n))-1
        conv = ((w*(K & b)) & b).to_bytes(7*n, 'little')
        for i in range(j+1, N+1):
            h = (i-j)*7
            val = int.from_bytes(conv[h:h+7], 'little')
            z[i] = 4*((i-j)*z[i]+2*(i+1)*val) % Q
    return row


def main():
    p = P
    L = forward()
    assert L[1:4] == [1, Q-36, 1728]
    print("forward operator to", N, "modulo", Q)
    outcome = [[0]*Q for _ in range(2)]
    for r in range(1, p):
        if pow(r, 20, p) != p-1:
            continue
        ok = [s for s in range(40) if (r+s) % 4 == 3 and (r+s) % 5]
        assert len(ok) == 8
        mu = L[r+p]*pow(L[r], -1, p) % p
        if not mu:
            assert r in (22, 38)
            # Only here use the exceptional valuation bound, for large q.
            for s in ok:
                outcome[(r+s) % 8 // 4][0] += p*p
            continue
        om = pow(mu, p*p, Q)
        U = [L[r+p*j]*pow(om, -j, Q) % Q for j in range(p)]
        # A restricted g=(U-U(0))/p with quadratic reduction gives this
        # derivative by centered differences, without finding any center.
        assert all((u-U[0]) % p == 0 for u in U)
        deriv = [((U[(i+1) % p]-U[i-1])//p)*pow(2, -1, p) % p
                 for i in range(p)]
        assert all((deriv[i]-deriv[0]-i*(deriv[1]-deriv[0])) % p == 0
                   for i in range(p))
        if r in (15, 27):
            s = {15: 12, 27: 4}[r]
            x, = [j for j, v in enumerate(deriv) if not v]
            value = pow(om, s, Q)*U[x] % Q
            assert value == {15: 2595, 27: 39577}[r]
            print("coincident center at r, q, m, value:", r, x, r+p*x, value)
        for s in ok:
            a = pow(om, s, Q)
            bins = outcome[(r+s) % 8 // 4]
            for j, u in enumerate(U):
                for t in range(p):
                    bins[a*(u+p*p*t*deriv[j]) % Q] += 1
    assert all(sum(row) == 80*p*p for row in outcome)
    for k in (1, 2, 3):
        rows = [[sum(row[i::p**k]) for i in range(p**k)] for row in outcome]
        count = [u+v for u, v in zip(*rows)]
        total = sum(count)
        size = sum(c > 0 for c in count)
        collision = Fraction(sum(c*c for c in count), total**2)
        diff = [u-v for u, v in zip(*rows)]
        tv = Fraction(sum(map(abs, diff)), total)
        signed = Fraction(4*sum(x*x for x in diff), total**2)
        print("digits support collision variation contrast:", k, size, collision, tv, signed)
        assert size == [36, 1098, 43859][k-1]
        assert tv == [Fraction(3, 20), Fraction(103, 410), Fraction(432, 1681)][k-1]
        if k == 3:
            assert collision == Fraction(1, 100)+Fraction(527+352*k, 640*p**k)
            high = (p*signed-old)/(p-1)
            assert high == Fraction(7, 400*p**2)
            print("primitive contrast at level three:", high)
        old = signed


if __name__ == "__main__":
    main()
