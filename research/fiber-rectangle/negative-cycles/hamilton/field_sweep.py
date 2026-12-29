"""Check two spectral measurements without compressing the source.
Run python -B field_sweep.py with rectangle_energy.py and its dependencies.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, prod

from rectangle_energy import coeff, submasks, walsh


def full_field(W, J, g):
    # Complement sites cost g, measured sites cost 1.
    N = len(W)
    c = {i: F(w, N) for i, w in enumerate(W) if i and w}
    d = {i: (i & J).bit_count() + g*(i & ~J).bit_count() for i in c}
    v = {i: c[i]/d[i] for i in c}
    second = -sum((v[i]*c[i] for i in c), F(0))
    third = sum((v[i]*v[j]*F(W[i ^ j], N) for i in c for j in c if i != j), F(0))
    return second, third


def finite_limit(W, J):
    n = (len(W)-1).bit_length()
    k = J.bit_count()
    factors = [(a, b) for a in range(k+1) for b in range(1, n-k+1)]
    d = 2*len(factors)
    # Clear the possible poles. The d-th forward difference extracts
    # d! times the leading coefficient of a polynomial of degree <= d.
    out = [F(0), F(0)]
    for i in range(d+1):
        g = i+1
        scale = prod((a+b*g)**2 for a, b in factors)*comb(d, i)*(-1)**(d-i)
        for j, x in enumerate(full_field(W, J, g)):
            out[j] += scale*x
    return tuple(x/(factorial(d)*prod(b*b for _, b in factors)) for x in out)


def columns(n, E):
    # Product implied by the connected components of the crossing graph.
    adj = [set() for _ in range(n)]
    for u, v in E:
        adj[u].add(v)
        adj[v].add(u)
    visited = set()
    factors = []
    for root in range(n):
        if root in visited:
            continue
        comp, todo = set(), [root]
        while todo:
            x = todo.pop()
            if x not in comp:
                comp.add(x)
                todo.extend(adj[x]-comp)
        visited.update(comp)
        size = len(comp)
        l = size//2
        if all(len(adj[u]) == 2 for u in comp):
            factors.extend([(l, True)]*2)
        elif size % 2:
            factors.extend([(l, False), (l+1, True)])
        else:
            factors.append((size, False))
    out = [1]
    for k, even_only in factors:
        new = [0]*(len(out)+k)
        for j in range(k+1):
            if even_only and j % 2:
                continue
            for i, v in enumerate(out):
                new[i+j] += comb(k, j)*v
        out = new
    return tuple(out)


@lru_cache(None)
def interpolate(samples):
    n = len(samples)
    # Cauchy system, general Gauss-Jordan solution without using its determinant.
    a = [[F(1, i+j+1) for j in range(n)] + [s] for i, s in enumerate(samples)]
    for j in range(n):
        z = a[j][j]
        assert z != 0
        a[j] = [x/z for x in a[j]]
        for i in range(n):
            if i != j:
                a[i] = [x-a[i][j]*y for x, y in zip(a[i], a[j])]
    return (F(1),) + tuple(row[-1] for row in a)


def sweep(n, E):
    W = walsh(n, E)
    sq = [0]*(n+1)
    for i, c in enumerate(W):
        sq[i.bit_count()] += c*c
    samples = tuple(sum((F(sq[j], (i+j)*sq[0]) for j in range(1, n+1)), F(0))
                    for i in range(n))
    result = interpolate(samples)
    assert result == columns(n, E)
    return W, result


def check():
    for n in range(3, 9):
        count = exact = 0
        seen = set()
        for split in range(1 << (n-1)):
            cut = sum(1 << i for i in range(n)
                      if (split >> i ^ split >> ((i+1) % n)) & 1)
            for mask in submasks(cut):
                E = [(i, (i+1) % n) for i in range(n) if mask >> i & 1]
                W, Wpoly = sweep(n, E)
                seen.add(Wpoly)
                count += 1
                if n <= 4:
                    for size in (1, 2):
                        for sites in combinations(range(n), size):
                            J = sum(1 << j for j in sites)
                            assert finite_limit(W, J) == coeff(W, J)[1:]
                            exact += 1
        print("cycle", n, "offset tests", count, "polynomials", len(seen),
              "two-field tests", exact)
    for E, target in [([(0, 1), (2, 3)], F(-59, 576)),
                      ([(0, 1), (2, 3), (1, 2)], F(-9, 64))]:
        W = walsh(4, E)
        a = full_field(W, 15, 1)
        assert a == (F(-103, 192), target)
        print("four free sites", str(a[0]), str(a[1]))
    for n in (6, 8):
        E = [(i, (i+1) % n) for i in range(n)]
        W, _ = sweep(n, E)
        # Two sites of each parity in an alternating cycle.
        J = 15
        s, t = finite_limit(W, J)
        assert (s, t) == coeff(W, J)[1:] and t
        print("alternating cycle", n, "four-site limit", str(s), str(t))
    print("Full-field and compressed perturbation coefficients agree.")


if __name__ == "__main__":
    check()
