"""Check the three-pole input and the first digit of the saved 5-adic jets.

Only integer arithmetic is used. These checks do not test NF, DGH, or
uniform estimates as X tends to infinity. Run under Python 3.10+.
"""
from math import comb
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")


def first_digit(length):
    # n(4-3v^2)=v^3-2v, v(0)=0. Recover v through degree length
    # because y involves n/v. Never divide by the value v(0).
    v = [0]*(length+1)
    square = [0]*(length+1)
    for k in range(1, length+1):
        square[k] = sum(v[i]*v[k-i] for i in range(k+1)) % 5
        cube = sum(v[i]*square[k-i] for i in range(k+1)) % 5
        v[k] = 3*(cube-4*int(k == 1)+3*square[k-1]) % 5
    assert v[1] == 3
    # b = y-2n-2, (v/n)*b=2(n+2).
    b = []
    for k in range(length):
        rhs = 4*int(k == 0)+2*int(k == 1)
        b.append(2*(rhs-sum(b[i]*v[k+1-i] for i in range(k))) % 5)
    y = [(x+2*int(i <= 1)) % 5 for i, x in enumerate(b)]
    return v, y


def conv(a, b, length):
    r = [0]*length
    for i, x in enumerate(a[:length]):
        for j, y in enumerate(b[:length-i]):
            r[i+j] += x*y
    return [t % 5 for t in r]


def elimination(y):
    # v=A/B, A=n*(2n+4), B=y-2n-2. Divide out n in the cubic
    # before substitution. Degree five term -n^2*(2n+4)^3 is nonzero.
    N = len(y)
    b = y.copy()
    b[0] -= 2
    b[1] -= 2
    u, a = [4, 2], [0, 4, 2]
    a2, b2 = conv(a, a, N), conv(b, b, N)
    terms = [(4, b, b2), (-3, b, a2), (-1, u, a2), (2, u, b2)]
    test = [0]*N
    for k, p, q in terms:
        test = [(x+k*t) % 5 for x, t in zip(test, conv(p, q, N))]
    assert not any(test)


def reduced_rank(data, degree):
    # Independent row reduction on the reduced formal graph, modulo 5.
    N = len(data)
    basis = {}
    ypower = [1]+[0]*(N-1)
    for j in range(degree+1):
        for i in range(degree-j+1):
            row = [0]*i+ypower[:N-i]
            for l in range(N):
                if not row[l]:
                    continue
                if l not in basis:
                    z = pow(row[l], -1, 5)
                    basis[l] = [x*z % 5 for x in row]
                    break
                a = row[l]
                row = [(x-a*b) % 5 for x, b in zip(row, basis[l])]
        ypower = conv(ypower, data, N)
    return len(basis)


def poles():
    # In F_25 with w^2=3. The two roots are w,-w.
    assert 3 not in {x*x % 5 for x in range(5)}
    for s in (1, -1):
        # A pair (a,b) represents a+b*w.
        v = (0, s % 5)
        den = (4-3*3) % 5
        num = (0, s*(3-2) % 5)
        deriv = (0, -6*s % 5)
        assert den == 0 and num == v != (0, 0) and deriv != (0, 0)
    # z=1/v gives z*n=(1-2z^2)/(4z^2-3).
    assert pow(-3, -1, 5) == 3
    print("poles: +/-sqrt(3) over F25 and infinity, all simple")


def main():
    poles()
    source = Path(__file__).resolve().parents[1] / "ternary" / "jets.txt"
    data = [0]
    for row in source.read_text(encoding="ascii").splitlines():
        j, x = map(int, row.split()[:2])
        assert j == len(data) and x % 5 == 0
        data.append(x//5 % 5)
    assert len(data) == 496
    v, y = first_digit(len(data))
    assert y == data and y[:4] == [0, 1, 3, 4]
    elimination(y)
    print("n^0 to n^495: first digit and quintic OK")
    for k in (4, 5, 10, 30):
        rank = reduced_rank(data, k)
        assert rank == comb(k+2, 2)-comb(k-3, 2)
        print("total degree", k, "rank mod 5", rank)
    print("PASS")


if __name__ == "__main__":
    main()
