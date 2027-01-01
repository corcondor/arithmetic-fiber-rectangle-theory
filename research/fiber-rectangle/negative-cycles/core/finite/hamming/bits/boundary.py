"""Boundary D < m < 2D for v(m)=b>=3, D=2^(2b+2).
Finite proof of the one-additional-bit estimate.
Requires Python >=3.10 and laurent.py from the Hurwitz supplement.
"""
import laurent
from laurent import Poly, expand
from even import Laurent, nu, low

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def static():
    """A(z) mod 1024 in z, and A(1-Y) mod 16 in Y."""
    _, z, w, _, dx = expand(10, 0)
    y = Poly({1: 1})
    W = z * w
    F = W
    for _ in range(3):
        F = W * dx(F)
    C = F
    for _ in range(10):
        C = F - 2 * dx(W * W * W * dx(C))
    assert C == F - 2 * dx(W * W * W * dx(C))

    def involution(p):
        out = Poly(0)
        for i in range(max(p), -1, -1):
            out = out * z + p.get(i, 0)
        return out

    p = involution(C)
    assert p.get(0, 0) == 0
    alpha = Poly({j - 1: a for j, a in p.items()}) * (1 - 2 * y)
    A = involution(alpha)
    assert A * z == (1 - 2 * z) * C and alpha[0] == 1
    laurent.mod = 16
    A = Poly(A)
    return alpha, A


def main():
    # For b >= 3, only 2I mod 4 contributes to E/2^(b+1) mod 16.
    for m in range(0, 64, 8):
        _, T = Laurent(m)
        laurent.mod = 4
        assert Poly(T) == {0: 1, -2: 1, -4: 2}
    for m in (0, 8):
        V = expand(4, m)[3]
        assert V == {4: 8, 2: 4, 1: 4, 0: 2, -1: 7, -2: 3, -4: 4}
    alpha, A = static()
    assert A == {5: 8, 4: 8, 3: 4, 2: 4, 1: 12, 0: 13}
    # For b >= 6, E/2^(b+1) mod 16 is an odd multiple of A*V.
    assert all(abs(j) <= 9 for j in A*V)
    for b in range(3, 6):
        B = 2*b + 3
        J = 1 << B
        count = 0
        for m in range(J//2 + (1 << b), J, 2 << b):
            r = m >> b
            e = m.bit_count() + 1
            E = A * (-r*(m+1)*V + (1 << (b-1))*r*r*(m+1)*T)
            top = 2*m - 1 - 5*J
            k = m - 1
            assert low(top, k, B+3) == e <= b+4
            for j, a in alpha.items():
                if j:
                    assert nu(a) + low(top-j, k-j, B+3) > e
            for j, a in E.items():
                assert b + 1 + nu(a) + low(top-j, k, B+3) > e
            count += 1
        print(f'b={b}, boundary cases={count}')
    print('All boundary inequalities passed.')


if __name__ == '__main__':
    main()
