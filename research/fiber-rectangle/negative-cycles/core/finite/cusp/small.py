"""Two finite tests for the small characteristics. No external modules.

The determinant computed by unfolding the operator on monomials tests
its zero eigenvalue at r. The other test uses the integral exponential
and compares two coefficients with different indices.
"""
from collections import Counter


def coefficient(x, y, k):
    return sum(x[i]*y[k-i] for i in range(max(0, k+1-len(y)), min(k+1, len(x))))


def kernel(p, n):
    # A = W W' = (W^2)'/2.  W = x + W(A - 2 D A).
    w, a, ww, da = [0, 1], [0], [0, 0], [0]
    for j in range(1, n+2):
        ww.append(coefficient(w, w, j+1) % p)
        a.append((j+1)*ww[-1]*pow(2, -1, p) % p)
        da.append((1-2*j)*a[-1] % p)
        w.append(coefficient(w, da, j+1) % p)
    return [coefficient(w, ww, i+2) % p for i in range(n+1)]


def first_det(p, r, K):
    # Start a putative eigenfunction of D + K f(D) at x^r.
    # Set all later resonant coefficients to zero.
    y = [2*r*r*(r+1) % p]
    for n in range(1, len(K)):
        j = n+r
        error = coefficient(K, y, n) % p
        if n % p == 0:
            if error:
                return n//p
            y.append(0)
        else:
            y.append(-error*2*j*j*(j+1)*pow(n, -1, p) % p)
    return None


def first_delta(p, r, K):
    f = 2*r*r*(r+1) % p
    # a = (D + f U) U, b = (D + f U) a
    U, a, G = [0], [0], [1]
    for n in range(1, len(K)):
        U.append(coefficient(K, G, n) % p)
        if n % p == 0:
            delta = (U[n]-U[n//p]) % p
            if delta:
                return n//p, delta
        a.append((n*U[n]+f*coefficient(U, U, n)) % p)
        b = (n*a[n]+f*coefficient(U, a, n)) % p
        G.append((-(6*r*r+4*r)*U[n]+(6*r+2)*a[n]-2*b) % p)
    return None, 0


def run(p):
    limit = (5*(p+2)*(p+3)-6)//12
    cap = limit if p <= 7 else (3 if p == 13 else 2)
    K = kernel(p, p*cap)
    counts, second, roots = Counter(), [], []
    test = 'structural'
    special = -pow(6, -1, p) % p
    for r in range(1, p-1):
        order, delta = first_delta(p, r, K)
        assert order == first_det(p, r, K)
        if order is None:
            assert cap == limit
            roots.append(r)
        elif order > 1:
            second.append((r, order, delta))
        counts[order] += 1
        if r == special:
            test = (order, delta)
    if p >= 7:
        assert set(roots) <= {special}
    assert roots == {5: [3], 7: [1]}.get(p, [])
    print(f'{p:3}  {cap:2}  {counts[1]:3}  {counts[2]:2}  {counts[3]:2}  {str(roots):4}  '
          f'{special:2}  {str(test):10}  {second}')


if __name__ == '__main__':
    print('  p cap  k=1 k=2 k=3  inf   r0   (k,delta)  (r,k,delta) for k>1')
    for prime in [5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
                  53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103]:
        run(prime)
