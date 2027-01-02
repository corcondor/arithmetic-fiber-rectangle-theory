"""Three parameter derivatives in divided powers, reduced mod 7. Requires python-flint."""
from flint import nmod_poly

if not __debug__:
    raise RuntimeError("Enable assertions")


def P(v):
    return nmod_poly(v, 7)


r = 4
N = 7**4 + 1
z = P([0, 1])
X = -2*z*(z-3)**5*(z+1)*(3*(z-1)**3*(z+2)**4).inverse_series_trunc(N+1)
J = (X.derivative()*X.right_shift(1).inverse_series_trunc(N)).truncate(N)
# W, V, K in the original x coordinate.
w, v = [0, 1], [0, 1]
for i in range(2, N):
    w.append(sum((1-2*j)*v[j]*w[i-j] for j in range(1, i)) % 7)
    v.append(sum(j*w[j]*w[i+1-j] for j in range(1, i+1)) % 7)
k = (P(w)**3).right_shift(2).truncate(N)
C = [int(k[i]) for i in range(N)]


def solve(source):
    # (1+2 K(E+1)^2) Y = source, source(0) = 0.
    assert not source[0]
    h = [0]*N
    y = [0]*N
    for i in range(1, N):
        y[i] = (int(source[i])-2*sum(C[i-j]*h[j] for j in range(1, i))) % 7
        h[i] = y[i]*(i+1)**2 % 7
    Y = P(y)
    assert (Y + 2*k*P(h) - source).truncate(N).is_zero()
    return Y


# Arrays represent series in y=m+1, coefficients being series in x.
def add(a, b):
    return [(x+y).truncate(N) for x, y in zip(a, b)]


def mul(a, b):
    return [sum((a[j]*b[i-j] for j in range(i+1)), P([])).truncate(N) for i in range(r)]


def scalar(s):
    return [P([i]) for i in s+[0]*(r-len(s))]


M = scalar([-1, 1])
two_m2 = mul(scalar([2]), mul(M, M))
F = mul(two_m2, scalar([0, 1]))
K = [k]+scalar([])[:-1]
L = mul(M, add(mul(scalar([3]), M), scalar([2])))
T = add(mul(scalar([-3]), M), scalar([-1]))
U = scalar([])
U[0] = solve(k)


def theta(A):
    return add([z*f.derivative() for f in A], mul(F, mul(U, A)))


def rhs():
    H = add(add(mul(L, U), mul(T, theta(U))), theta(theta(U)))
    return add(K, mul(K, mul(scalar([-2]), H)))


for i in range(1, r):
    U[i] = solve(rhs()[i])
assert U == rhs()
B = [1, -1, 2, -2, 3]
for i, expected in [(1, [0]*5), (2, [0]*5), (3, [3, 0, 0, 4, 0])]:
    G = mul(two_m2, U)[i]
    A = (J*G.compose_mod(X.truncate(N), z**N)).truncate(N)
    moments = [int(A[343*j]) for j in range(1, 8)]
    assert moments == [sum(c*pow(b, -j, 7) for b, c in zip(B, expected)) % 7
                       for j in range(1, 8)]
    print("degree", i, "moments", moments, "residues", expected)
