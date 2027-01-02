"""Bound heights of low-degree polynomial relations for the two-adic R and g.

Python 3.10+, no dependencies. Input JSON keys: precision (bits of g),
R (at least precision+3 bits), g (root congruent to 1 modulo 4).
Run "python heights.py digits.json --write bases.json" for generation or
"python heights.py digits.json --verify bases.json" for certification alone.
The verifier uses membership and leading Gram determinants, independent of LLL.
"""
import argparse
import json
from math import isqrt
from pathlib import Path

DEGREES = (1, 2, 3, 4, 5, 6, 7, 8)


def require(test, reason):
    if not test:
        raise ValueError(reason)


def integer_lll(x, bits, degree):
    """Ordinary LLL with delta=3/4, using integer Gram-Schmidt data."""
    m = 1 << bits
    n = degree + 1
    # Rows span the congruence kernel. Orthogonal rows before reduction
    # are m*e_0, e_1, ..., e_{n-1}. D[j] is the (j+1)st Gram determinant.
    B = [[int(i == j) for j in range(n)] for i in range(n)]
    B[0][0] = m
    D = [m*m]*n + [1]   # D[-1]=1
    L = [[0]*n for _ in range(n)]  # L[i][j] = mu[i][j]*D[j], i>j
    for i in range(1, n):
        B[i][0] = (-pow(x, i, m)) % m
        L[i][0] = m*B[i][0]

    def reduce(i, j):
        if 2*abs(L[i][j]) <= D[j]:
            return
        r = (2*L[i][j]+D[j])//(2*D[j])
        B[i] = [a-r*b for a, b in zip(B[i], B[j])]
        for h in range(j):
            L[i][h] -= r*L[j][h]
        L[i][j] -= r*D[j]

    k = 1
    while k < n:
        j = k-1
        reduce(k, j)
        t = L[k][j]
        a = D[k]*D[j-1] + t*t
        if 4*a >= 3*D[j]*D[j]:
            for h in reversed(range(j)):
                reduce(k, h)
            k += 1
            continue
        old, new = D[j], a//D[j]
        B[j], B[k] = B[k], B[j]
        L[j][:j], L[k][:j] = L[k][:j], L[j][:j]
        for i in range(k+1, n):
            b = (D[k]*L[i][j] - t*L[i][k])//old
            L[i][j] = (new*L[i][k] + t*b)//D[k]
            L[i][k] = b
        D[j] = new
        k = max(1, k-1)
    return B


def certify(x, bits, degree, B):
    """Every nonzero relation of degree <= degree has height > H."""
    m = 1 << bits
    n = degree + 1
    require(len(B) == n, "wrong number of basis vectors")
    powers = [pow(x, j, m) for j in range(n)]
    for row in B:
        require(len(row) == n and all(type(a) is int for a in row), "invalid row")
        require(sum(a*b for a, b in zip(row, powers)) % m == 0, "not in kernel")
    # Bareiss elimination on the Gram matrix, no pivoting for a basis.
    G = [[sum(a*b for a, b in zip(u, v)) for v in B] for u in B]
    prev = 1
    bounds = []
    for k in range(n):
        current = G[k][k]
        require(current > 0, "zero Gram determinant")
        bounds.append(isqrt((current-1)//(n*prev)))
        for i in range(k+1, n):
            for j in range(k+1, n):
                z = G[i][j]*current - G[i][k]*G[k][j]
                G[i][j], rem = divmod(z, prev)
                require(rem == 0, "nonintegral minor")
        prev = current
    require(prev == m*m, "sublattice index is incorrect")
    H = min(bounds)
    require(H < max(abs(a) for a in B[0]), "bound sanity check failed")
    return H


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", nargs="?", type=Path, default=Path("digits.json"))
    choices = p.add_mutually_exclusive_group()
    choices.add_argument("--write", type=Path, help="save bases as exact certificates")
    choices.add_argument("--verify", type=Path, help="verify existing bases without LLL")
    args = p.parse_args()
    data = json.loads(args.input.read_text())
    bits, R, g = (int(data[key]) for key in ("precision", "R", "g"))
    require(bits >= 13 and R % 65536 == 33940, "unexpected R(0) prefix")
    require(g % 4 == 1 and (R*g*g-20) % (1 << (bits+3)) == 0, "wrong g")
    bank = json.loads(args.verify.read_text()) if args.verify else {}
    print("number bits degree H.bit_length()-1 H (all nonzero heights exceed H)")
    for tag, x, prec in (("R", R, bits+3), ("g", g, bits)):
        for degree in DEGREES:
            key = tag+str(degree)
            if not args.verify:
                bank[key] = integer_lll(x, prec, degree)
            H = certify(x, prec, degree, bank[key])
            print(tag, prec, degree, H.bit_length()-1, H, flush=True)
    if args.write:
        args.write.write_text(json.dumps(bank, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
