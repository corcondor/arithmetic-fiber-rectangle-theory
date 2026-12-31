"""Verify actual power series of the ODE at the moving poles, mod p.

No symbolic formula for the slope is used to construct the series.
We work through t^(5p-1), leaving the rows 6, p-1 free first, and then
compute the residual determinant in the two exceptional rows 0 and 5.
"""
from cm_pairs import coefficient


def inverse(den, p):
    return pow(den, -1, p)


def value(coeffs, h, p):
    return sum(c * pow(h, j, p) for j, c in enumerate(coeffs)) % p


def trajectory(p, h, slope, h2=0, third=0, h4=0):
    # U=t^2 A. The parameter q=slope*t^p+third*t^(3p).
    U, sq = [p-3], [9]
    obs = []
    for i in range(1, 5*p):
        idx, j = divmod(i, p)
        middle = sum(U[l]*U[i-l] for l in range(1, i))
        z = 2*(middle-(U[i-2] if i >= 2 else 0))
        if i >= p+1:
            z += 2*slope*sq[i-p-1]
        if i >= 3*p+1:
            z += 2*third*sq[i-3*p-1]
        if j in (6, p-1):
            u = [3*h*inverse(28, p) % p, 0, h2, 0, h4][idx] if j == 6 else 0
            obs.append(z % p)
        else:
            u = -z * inverse((j-6)*(j+1), p) % p
        U.append(u)
        sq.append((middle-6*u) % p)
    return U, obs


def solve(p, h):
    def test(*a):
        return trajectory(p, h, *a)[1]
    # The energy obstruction after removing q=0 is linear to this order.
    x, y = test(1)[4], test(2)[4]
    v = (1-2*x*inverse(y-2*x, p)) % p

    def lift(k, *prev):
        b = test(*prev)[k]
        return -b*inverse(test(*prev, 1)[k]-b, p) % p

    c = lift(5, v)
    d = lift(8, v, c)
    e = lift(9, v, c, d)
    U, obs = trajectory(p, h, v, c, d, e)
    assert not any(obs)
    return U, v, c, d, e


def determinant(p, U, v, third, r):
    # B=t A'/A, C=2 t^2-B^2, V=4 r t q U.
    n = len(U)
    B, C, V = [], [], []
    for i, u in enumerate(U):
        b = (i-2)*u - sum(B[j]*U[i-j] for j in range(i))
        B.append(b*inverse(-3, p) % p)
        C.append((2*(i == 2)-sum(B[j]*B[i-j] for j in range(i+1))) % p)
        V.append(4*r*((v*U[i-p-1] if i > p else 0) +
                      (third*U[i-3*p-1] if i > 3*p else 0)) % p)
    assert (B[0], C[0], V[0]) == (p-2, p-4, 0)
    # Eliminate all rows except 0,5 by forward substitution in t.
    def column(start):
        a, R = [], []
        for i in range(n):
            z = 0
            for l, u in enumerate(a):
                if u:
                    z += u*(l*((l-1)*B[i-l]+C[i-l])+V[i-l])
            j = i % p
            if j in (0, 5):
                a.append(int(i == start))
                R.append(z % p)
            else:
                a.append(-z*inverse(j*j*(j-5), p) % p)
        return R

    x, y = column(0), column(5)
    det = [sum(x[2*j]*y[2*(i-j)+1]-x[2*j+1]*y[2*(i-j)]
               for j in range(i+1)) % p for i in range(5)]
    return y[2], det


def check(p, h, J):
    U, v, c, d, e = solve(p, h)
    J = value(J, h, p)
    assert J == 3*v % p and J
    long = -1500*J*inverse(inverse(3, p)+9*h, p) % p
    rs = [0, 1, p-1, -inverse(6, p) % p, 2, 3]
    for r in rs:
        L, D = determinant(p, U, v, d, r)
        assert L == long and not any(D[:4])
        assert (2*D[4]+3*long*(v**3)*r*(r+1)*(6*r+1)) % p == 0
    print(p, h, v, c, d, e, long)


def main():
    print("p h slope U6[2] q[3] U6[4] long")
    n = 0
    for p in (13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73):
        H, J = coefficient(p, p-1), coefficient(p, p-2)
        for h in range(p):
            if not value(H, h, p):
                check(p, h, J)
                n += 1
    print("rational poles tested:", n, "determinant expansions:", 6*n)


if __name__ == "__main__":
    main()
