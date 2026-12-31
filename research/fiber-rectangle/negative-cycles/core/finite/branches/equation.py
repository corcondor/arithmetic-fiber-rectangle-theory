"""The same certificate with two ways of computing the resultant, p=41.

The default compiles surface.cpp in a temporary directory. The optional
--flint route uses python-flint, different derivative and resultant routines,
and a second check of each factorization. No input data are required.
"""
import argparse
import hashlib
import math
import os
from pathlib import Path
import subprocess
import tempfile

P = 41


def interpolate(flags):
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / ("surface.exe" if os.name == "nt" else "surface")
        src = Path(__file__).with_name("surface.cpp")
        subprocess.run([os.getenv("CXX", "g++"), "-O3", "-std=c++17", *flags,
                        "-UNDEBUG", str(src), "-o", str(exe)], check=True)
        return parse(subprocess.check_output([str(exe)], text=True))


def parse(text):
    a = {}
    for line in text.splitlines():
        i, j, c = map(int, line.split())
        assert (i, j) not in a and 0 < c < P
        a[i, j] = c
    return a


def elimination():
    from flint import nmod_mpoly_ctx
    ctx = nmod_mpoly_ctx.get(("r", "v", "u"), P, "lex")
    r, v, u = ctx.gens()
    # J[i] is the i-th time derivative of the position. S[i] is
    # the i-th derivative of the square, formed by the product rule.
    J = [r, v]
    S = [0]
    for i in range(P):
        S.append(sum(math.comb(i, k) * J[k] * J[i-k] for k in range(i+1)))
        J.append(2 * (J[i] - u * S[-1] - i * S[-2]))
    assert J[P].degrees()[1] == J[P+1].degrees()[1] == 13
    res = J[P].resultant(J[P+1], 1)
    terms = {}
    for (i, k, j), a in res.to_dict().items():
        assert not k and i >= 1 and j >= 14
        terms[int(i)-1, int(j)-14] = int(a)
    scale = pow(terms[247, 353], -1, P)
    return {ij: c*scale % P for ij, c in terms.items()}


def trim(a):
    while a and not a[-1]:
        a.pop()
    return a


def monic(a):
    if not a:
        return []
    inv = pow(a[-1], -1, P)
    return [b * inv % P for b in a]


def gcd(a, b):
    a, b = trim(list(a)), trim(list(b))
    while b:
        b = monic(b)
        while len(a) >= len(b):
            t = a[-1]
            n = len(a) - len(b)
            for i, c in enumerate(b):
                a[i+n] = (a[i+n] - t*c) % P
            trim(a)
        a, b = b, a
    return monic(a)


def packed_columns(f):
    # Column j is X^(41j) mod f, packed in 3-byte slots.
    # A dot product before reduction is at most 353*40^2 < 2^24.
    assert f[-1] == 1 and (len(f)-1)*(P-1)**2 < 2**24
    n = len(f)-1
    a = [1] + [0]*(n-1)
    columns = []
    for j in range(n):
        columns.append(int.from_bytes(b"".join(x.to_bytes(3, "little")
                                                for x in a), "little"))
        for _ in range(P):
            t = a[-1]
            a = [0] + a[:-1]
            if t:
                a = [(b-t*c) % P for b, c in zip(a, f)]
    return columns


def verify_degrees(f, expected, flint):
    f = monic(f)
    n = len(f)-1
    assert n == sum(expected)
    assert gcd(f, [i*c % P for i, c in enumerate(f)][1:]) == [1]
    needed = {j for d in expected for j in range(1, d+1) if d % j == 0}
    cols = packed_columns(f)
    found = []
    a = [0, 1] + [0]*(n-2)
    for d in range(1, max(needed)+1):
        b = sum(x*c for x, c in zip(a, cols)).to_bytes(3*n, "little")
        a = [int.from_bytes(b[i:i+3], "little") % P for i in range(0, 3*n, 3)]
        if d in needed:
            t = a.copy()
            t[1] = (t[1]-1) % P
            size = len(gcd(t, f))-1
            extra = size - sum(k for k in found if d % k == 0)
            assert extra >= 0 and extra % d == 0
            found.extend([d] * (extra//d))
    assert found == expected
    if flint:
        from flint import nmod_poly
        actual = sorted(t.degree() for t, m in nmod_poly(f, P).factor()[1]
                        for _ in range(m))
        assert actual == found
    return found


def subsets(L):
    a = {0}
    for d in L:
        a |= {k+d for k in a}
    return a


def fits_blocks(L, size):
    # Partition cycles of an element according to the orbits of its blocks.
    # One orbit of t blocks consumes size*t points, all in cycles of
    # lengths divisible by t. This necessary test suffices for exclusion.
    if not L:
        return True
    for mask in range(1, 1 << len(L), 2):
        part = [v for j, v in enumerate(L) if mask >> j & 1]
        q, r = divmod(sum(part), size)
        if r or any(d % q for d in part):
            continue
        rest = [v for j, v in enumerate(L) if not (mask >> j & 1)]
        if fits_blocks(rest, size):
            return True
    return False


def check(a, flint):
    assert len(a) == 23261 and a[247, 353] == 1
    C = [[0]*354 for _ in range(248)]
    for (i, j), c in a.items():
        assert 0 <= i <= 247 and 0 <= j <= 353 and (i+j) % 2 == 0
        C[i][j] = c
    d = []
    for row in C:
        d = gcd(d, row)
    assert d == [1] and any(C[0]) and any(row[0] for row in C)
    digest = hashlib.sha256(b"".join(map(bytes, C))).hexdigest()
    print("p=41   degrees in position and time: 247 353")
    print("terms", len(a), "primitive in position, even combined parity")
    print("sha256 (248 x 354 bytes, row-major, position first)", digest)
    A, B = [1, 36, 210], [2, 3, 55, 187]
    for u, expected in [(3, A), (5, B)]:
        t = [sum(c*pow(u, j, P) for j, c in enumerate(row)) % P for row in C]
        print("u", u, verify_degrees(t, expected, flint))
    assert subsets(A) & subsets(B) == {0, 247}
    assert not any(fits_blocks(B, b) for b in [13, 19])
    assert math.prod(B[1:]) % 2 and (len(A)-len(B)) % 2
    assert 247 == 13*19
    print("common proper degrees: none. admissible proper block sizes: none")
    exp = {(i, j): (354+i-j)//2 for i, j in a}
    lo, hi = min(exp.values()), max(exp.values())
    assert (lo, hi) == (118, 259)
    print("equation in x and u*rho: degrees", hi-lo, 353)
    C1, C2 = [11, 29, 40, 123, 150], [1, 352]
    for x, expected in [(4, C1), (38, C2)]:
        z = [0]*354
        for (i, j), c in a.items():
            z[j] = (z[j]+c*pow(x, exp[i, j]-lo, P)) % P
        print("x", x, verify_degrees(z, expected, flint))
    assert math.gcd(math.prod(C1[1:]), 11) == 1
    assert (len(C1)-len(C2)) % 2 and 10*10 < 352
    print("cycle tests: one transposition, one 11-cycle, both polarities")


if __name__ == "__main__":
    cmd = argparse.ArgumentParser()
    route = cmd.add_mutually_exclusive_group()
    route.add_argument("--flint", action="store_true")
    route.add_argument("--compare", type=Path, help="compare C++ output and FLINT")
    cmd.add_argument("--cxxflag", action="append", default=[])
    opts = cmd.parse_args()
    if opts.compare:
        data = parse(opts.compare.read_text(encoding="utf8"))
        assert data == elimination()
    elif opts.flint:
        data = elimination()
    else:
        data = interpolate(opts.cxxflag)
    check(data, opts.flint or opts.compare is not None)
