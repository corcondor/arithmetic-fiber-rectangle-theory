"""Quadratic reverse closure and a public example with 15 hyperplanes over GF(2)."""
from itertools import combinations_with_replacement
from collapse import table, rank, dot, kernel, ids, span
def reverse_closure(allowed, initial, outputs=()):
    """The constant 1 must belong to initial. Inputs are bitpacked truth tables."""
    L = list(table(allowed).values())
    Z = list(table(initial).values())
    assert rank(L + Z) == len(L)
    while True:
        P = [u & v for u, v in combinations_with_replacement(Z + list(outputs), 2)]
        mask = (1 << len(L)) - 1
        joint = [dot(L, x & mask) for x in kernel(L + P)]
        Y = list(table(Z + joint).values())
        assert len(Y) == len(L) + rank(P) - rank(L + P)
        if len(Y) == len(Z):
            return Y
        Z = Y
def hyperplane(A, normal):
    p = next(ids(normal))
    return [x ^ (A[p] if normal >> j & 1 else 0)
            for j, x in enumerate(A) if j != p]
def test():
    # All 64 inputs. The first three optional functions are successive products.
    x = [sum(1 << v for v in range(64) if v >> j & 1) for j in range(6)]
    F = [(1 << 64) - 1] + x
    u = x[0] & x[1]
    v = u & x[2]
    w = v & x[3]
    A = [u, v, w, x[1] & x[2] & x[3] & x[4]]
    controls = [w & x[4], x[5]]
    base = F + controls[:1]
    assert rank(base + A) == len(base) + len(A)
    def ready(H):
        Z = reverse_closure(base + H, F)
        return rank(Z + controls) == len(Z)
    ok = [t for t in range(1, 16) if ready(hyperplane(A, t))]
    assert ok == [8]
    # Independently enumerate all 67 subspaces via row reduction.
    spaces = {tuple([0])}
    for dim in range(1, 5):
        for W in list(spaces):
            if len(W) != 1 << (dim - 1):continue
            for t in range(1, 16):
                if t not in W:spaces.add(tuple(sorted(W + tuple(w ^ t for w in W))))
    valid = [W for W in spaces if ready([dot(A, t) for t in table(W).values()])]
    assert len(spaces) == 67 and sorted(map(len, valid)) == [8, 16]
    print("successful normals", ok)
    print("all subspaces", len(spaces), "successful", len(valid), "minimum dimension", 3)
if __name__ == '__main__':
    if not __debug__:raise RuntimeError("Enable assertions")
    test()
