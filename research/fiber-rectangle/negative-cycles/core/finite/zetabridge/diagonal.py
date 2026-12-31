"""Check diagonal.md using centered determinants, independent of excursion counts.
Python 3.10+, no external packages. Run with assertions enabled.
"""
from fractions import Fraction as F
from math import comb, factorial

if not __debug__:
    raise RuntimeError("Enable assertions")


def ode(size):
    # W, V=W W', B=(W d/dx)^2 V, K_i=[x^(i+2)] W^3.
    w, v = [0, 1], [0, 1]
    for i in range(2, size + 1):
        w.append(sum((1-2*j)*v[j]*w[i-j] for j in range(1, i)))
        v.append(sum(j*w[j]*w[i+1-j] for j in range(1, i+1)))

    def derivative(a):
        return [sum(j*a[j]*w[i+1-j] for j in range(1, i+1)) for i in range(size+1)]

    sq = [sum(w[j]*w[i-j] for j in range(1, i)) for i in range(size+2)]
    k = [0] + [sum(sq[j]*w[i+2-j] for j in range(2, i+2)) for i in range(1, size+1)]
    return derivative(derivative(v)), k


def coefficients(m, B, K):
    # Direct product of the monic operators. Normalize by L_m(0).
    h = [[]]+[[0]*(j-1)+[B[j]] for j in range(1, m+1)]
    for n in range(1, m):
        for j in range(m, n, -1):
            y = [(j-n)*v for v in h[j]]
            for i in range(n, j):
                c = 2*(j+1)*i*i*K[j-i]
                for k, v in enumerate(h[i]):
                    y[k+j-i-1] += c*v
            h[j] = y
    assert h[m][0]*4**(m-1) == 8**(m-1)*factorial(m-1)**2*factorial(m+1)//2
    return [F(z, h[m][0]) for z in h[m]]


def trace(m, q, j, K):
    # q is the maximum walk length and j the maximum diagonal shift.
    size = 2*j + 1
    zero = [F(0)]*size
    one = [F(1)]+zero[1:]

    def add(a, b, k=1):
        return [u+k*v for u, v in zip(a, b)]

    def mul(a, b):
        c = zero.copy()
        for i, u in enumerate(a):
            if u:
                for k, v in enumerate(b[:size-i]):
                    if v:
                        c[i+k] += u*v
        return c

    def weight(i):
        # Taylor coefficients of x^2 d_i(x) after canceling poles.
        shift = 2 - 2*int(i == 0) - int(i == -1)
        out = zero.copy()
        if shift < size:
            out[shift] = F(m-i, 2)
        if shift+1 < size:
            out[shift+1] = F(-1, 2)
        for k in (i, i, i+1):
            if k:
                out = mul(out, [F((-1)**h, k**(h+1)) for h in range(size)])
        return out

    # [x^b t^l] det(I-t x^2 A diag(d_i)) by the run formula.
    # All walks visiting 0 or -1 of length at most q lie in [-q,q].
    weights = [weight(i) for i in range(-q, q+1)]
    det = [[one]+[zero]*q]
    for h in range(1, len(weights)+1):
        row = det[-1].copy()
        segment = one
        for length in range(1, min(h, q)+1):
            segment = mul(segment, weights[h-length])
            left = det[max(0, h-length-1)]
            for l in range(length, q+1):
                row[l] = add(row[l], mul(left[l-length], segment), K[length+1])
        det.append(row)
    D = det[-1]
    P = [zero]
    for l in range(1, q+1):
        out = add(zero, D[l], -l)
        for k in range(1, l):
            out = add(out, mul(D[k], P[l-k]), -1)
        P.append(out)
    return P


def verify(m, shift):
    start = shift+1
    degree = 2*shift
    q = start+degree+1+shift
    B, K = ode(max(q+1, m))
    R = coefficients(m, B, K)
    R.extend([F(0)]*max(0, shift+1-m))
    P = trace(m, q, shift, K)
    for j in range(shift+1):
        def Z(n):
            return sum(R[j-l]*F(n, n+l)*P[n+l][2*l] for l in range(j+1))/F(3*m, 2)**n
        d = 2*j
        vals = [Z(n) for n in range(start, start+d+2)]
        rj = sum((-1)**i*comb(start+i-1, i)*comb(start+d, d-i)*vals[i] for i in range(d+1))
        assert rj == R[j]
        for _ in range(d):
            vals = [v-u for u, v in zip(vals, vals[1:])]
        assert vals[0] == vals[1] == F(121*(m+1)**2, 6*m)**j
    print("m =", m, "shifts 0 through", shift, "constant terms and exact top differences verified")


if __name__ == "__main__":
    for pair in [(1, 2), (3, 2), (4, 3), (7, 2), (13, 2), (29, 2), (48, 2)]:
        verify(*pair)
