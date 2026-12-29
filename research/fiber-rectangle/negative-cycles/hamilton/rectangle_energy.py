"""Reconstruct all mixed bits from energy coefficients with at most two free sites.
No floating point. Run python -B rectangle_energy.py, with path_lifts.py beside it.
"""
from fractions import Fraction as F
from itertools import combinations
from path_lifts import submasks, transform


def walsh(n, edges):
    # Values of the four-corner phase, after forming the two differences.
    return transform([(-1)**sum((s >> a) & (s >> b) & 1 for a, b in edges)
                      for s in range(1 << n)])


def coeff(W, R):
    # Direct perturbation expression, using actual Walsh amplitudes.
    U = list(submasks(R))
    U.remove(0)
    a = len(W)
    x = F(W[0], a)
    y = -sum((F(W[i]**2, a*a*i.bit_count()) for i in U), F(0))
    z = sum((F(W[i]*W[i ^ j]*W[j], a**3*i.bit_count()*j.bit_count())
             for i in U for j in U if i != j), F(0))
    return x, y, z


def brute(n, E, S):
    # A separate eigenvector recursion in the bit basis for two unfrozen sites.
    # The unperturbed cost in this basis is sum of (I-X)/2. The ground vector
    # is constant 1 in intermediate normalization.
    r = len(S)
    g = [F(0)]*(1 << r)
    for s in range(1 << n):
        i = sum(((s >> a) & 1) << j for j, a in enumerate(S))
        g[i] += F((-1)**sum((s >> a) & (s >> b) & 1 for a, b in E), 1 << (n-r))
    old = [[F(1)]*len(g)]
    energy = []
    for k in range(1, 4):
        rhs = [a*b for a, b in zip(g, old[-1])]
        energy.append(sum(rhs)/len(g))
        if k == 3:
            break
        for j, e in enumerate(energy, 1):
            rhs = [v-e*u for v, u in zip(rhs, old[k-j])]
        # Invert the one- or two-site Laplacian on mean-zero vectors.
        if r == 1:
            old.append([-v for v in rhs])
        else:
            parity = sum(x*((-1)**i.bit_count()) for i, x in enumerate(rhs))/4
            old.append([-v+parity*((-1)**i.bit_count())/2 for i, v in enumerate(rhs)])
    return tuple(energy)


def readout(n, X, W):
    # Integer scaling of the 2nd and 3rd coefficients for |R| <= 2.
    a = {i for i in range(n) if -W[1 << i]**2 < 0}
    pairs, beta = set(), {}
    for i, j in combinations(range(n), 2):
        b, c, d = W[1 << i], W[1 << j], W[(1 << i) | (1 << j)]
        second = -(2*b*b+2*c*c+d*d)   # coefficient times 2*N^2
        third = 4*b*c*d                # coefficient times N^3
        if i not in a and j not in a and second:
            assert (i in X) == (j in X)
            pairs.add(frozenset((i, j)))
        if i in a and j in a and (i in X) != (j in X):
            assert third
            beta[i, j] = beta[j, i] = int(third < 0)
    return a, pairs, beta


def reconstruct(n, X, data):
    # No access to the phase or its Walsh amplitudes from here on.
    a, pairs, beta = data
    if not a:
        return set(range(n)) if pairs else set()
    actual = set()
    for j in a:
        if frozenset(((j-1) % n, (j+1) % n)) in pairs:
            actual.update(((j-1) % n, j))
    used = actual | {(i+1) % n for i in actual}
    X0, Y0 = sorted((a-used) & X), sorted(a-used-X)
    assert len(X0) == len(Y0)
    for y in Y0:
        ns = []
        for mask in range(1 << len(X0)):
            if all(sum(beta[x, j] for b, x in enumerate(X0) if mask >> b & 1)
                   % 2 == (y == j) for j in Y0):
                ns.append(mask)
        assert len(ns) == 1
        for b, x in enumerate(X0):
            if ns[0] >> b & 1:
                assert (x-y) % n in (1, n-1)
                actual.add(x if (x+1) % n == y else y)
    return actual


def all_cycles():
    for n in range(3, 9):
        count = direct = 0
        for split in range(1 << (n-1)):
            X = {i for i in range(n) if split >> i & 1}
            cut = sum(1 << i for i in range(n) if (i in X) != ((i+1) % n in X))
            for mask in submasks(cut):
                E = [(i, (i+1) % n) for i in range(n) if mask >> i & 1]
                W = walsh(n, E)
                assert reconstruct(n, X, readout(n, X, W)) == {i for i, j in E}
                count += 1
                if n <= 5:
                    for t in [1, 2]:
                        for S in combinations(range(n), t):
                            assert coeff(W, sum(1 << j for j in S)) == brute(n, E, S)
                            direct += 1
        assert count == (3**n + (-1)**n)//2
        print("cycle", n, "cuts with chosen crossing subsets", count, "bit recursions", direct)


def examples():
    for n, E in [(3, [(0, 1)]), (3, [(0, 1), (1, 2)]),
                 (4, [(i, (i+1) % 4) for i in range(4)])]:
        W = walsh(n, E)
        c = coeff(W, (1 << n)-1)
        print("rank one", len(E), "edges", str(c[0]), str(c[1]))
    U = walsh(4, [(0, 1), (2, 3)])
    V = walsh(4, [(0, 1), (2, 3), (2, 1)])
    assert list(map(abs, U)) == list(map(abs, V))
    for f, eps in [(U, 1), (V, -1)]:
        got = coeff(f, (1 << 0) | (1 << 3))
        assert got == (F(1, 4), -F(5, 32), F(eps, 16))
        print("two free qubits", *(str(x) for x in got))
    for n in (4, 6, 8):
        E = [(i, (i+1) % n) for i in range(n)]
        U = walsh(n, E)
        P = list(range(n))
        P[1], P[3] = P[3], P[1]
        V = walsh(n, [(P[a], P[b]) for a, b in E])
        if n == 4:
            assert U == V
        else:
            assert U != V and all(u == v for i, (u, v) in enumerate(zip(U, V))
                                 if i.bit_count() <= 3)
            print("unknown order", n, "all coefficients of support at most three agree")


if __name__ == "__main__":
    examples()
    all_cycles()
    print("Reconstruction and direct recursions agree.")
