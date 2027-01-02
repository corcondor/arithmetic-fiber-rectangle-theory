"""Finite Laurent identities and low-borrow inequalities for all even depths.

Use Python >=3.10 without -O and laurent.py from the Hurwitz supplement.
All checks are in finite rings, not scans over a range of depths.
"""
import laurent
from laurent import Poly, expand

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def nu(a):
    return (a & -a).bit_length() - 1 if a else float('inf')


def low(T, k, L):
    return sum(T % (1 << j) < k % (1 << j) for j in range(1, L + 1))


def Laurent(m):
    """m runs through all even residues mod 64. Return V and 2I mod 8."""
    H, z, w, V, dx = expand(6, m)
    assert H.get(0, 0) % 32 == 20
    T = Poly(0)
    for j, a in H.items():
        if j:
            b = j & -j
            # Nonzero H mod 64 lies in [-12,23]. Terms outside this
            # interval cannot affect 2I mod 8 by the Laurent bounds.
            assert abs(j) < 32 and 2 * a % b == 0
            T += (Poly({j: 1}) - 1) * (2 * a // b * pow(j // b, -1, 8))
    laurent.mod = 8
    V, T = Poly(V), Poly(T)
    if m % 4:
        assert V == {2: 4, 1: 4, 0: 2, -1: 3, -2: 3, -3: 4, -4: 4}
        assert T == {0: 1, -2: 5, -4: 2}
    else:
        assert V == {2: 4, 1: 4, 0: 2, -1: 7, -2: 3, -4: 4}
        assert T == {0: 1, -2: 1, -4: 6}
    return V, T


def static():
    """A(z) mod 512 in z, and A(1-Y) mod 8 in Y."""
    _, z, w, _, dx = expand(9, 0)
    y = Poly({1: 1})
    W = z * w
    F = W
    for _ in range(3):
        F = W * dx(F)
    C = F
    for _ in range(9):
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
    laurent.mod = 8
    A = Poly(A)
    assert A == {0: 5, 1: 4, 2: 4, 3: 4}
    return alpha, A


def correction(b, r, V, twoI):
    """Q mod 8. Only r mod 8 and min(b,4) matter."""
    M = (r << b) + 1
    X = r * r * M * twoI
    Q = (-r * M * V + (1 << (b - 1)) * X + (1 << (3*b - 2)) * X * X
         - (1 << (2*b)) * r * M * V * X)
    laurent.mod = 4
    small = Poly(Q)
    assert set(small) <= {-2, -1, 0}
    if b == 1:
        if r % 4 == 1:
            assert small == {0: 3, -1: 3, -2: 2}
        else:
            assert small == {0: 3, -1: 1}
    laurent.mod = 8
    return Q


def main():
    table = {m: Laurent(m) for m in range(0, 64, 2)}
    alpha, A = static()
    for b in range(1, 6):
        B = 2*b + 3
        J = 1 << B
        count = 0
        for R in range(1 << b, J, 2 << b):
            r = R >> b
            Q = correction(b, r, *table[R % 64])
            E = Q * A
            if b >= 4:
                assert all(abs(j) <= 7 for j in E)
                assert Q == correction(4, r % 8, *table[0])
            e = R.bit_count() - 1 + int(R > J//2)
            assert e <= b + 3
            for parity in (0, 1):
                top = 2*R - 1 - J
                k = R - 1 + parity*J
                assert low(top, k, B + 1) == e
                assert (top % (2*J) < k % (2*J)) == (R > J//2)
                for j, a in alpha.items():
                    if j:
                        assert nu(a) + low(top-j, k-j, B+1) > e
                for j, a in E.items():
                    assert b + 1 + nu(a) + low(top-j, k, B+1) > e
                count += 1
        print(f'b={b}, low-borrow cases={count}')
    print('All even Laurent identities and inequalities passed.')


if __name__ == '__main__':
    main()
