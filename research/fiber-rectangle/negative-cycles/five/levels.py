"""Independent floating-point check for the 15-spin example, with J=1.

Uses the full 4**5 basis symmetric inside each triple. No permutation
symmetry between triples or projection onto the 20-state manifold is used.
Run separately with NumPy and SciPy. Rounded output is diagnostic.
"""

from itertools import product
from math import sqrt

import numpy as np
from scipy.linalg import eigh

if not __debug__:
    raise RuntimeError("Run without -O")


def matrix():
    states = list(product(range(4), repeat=5))
    n = len(states)
    addr = {s: i for i, s in enumerate(states)}
    flip = np.zeros((n, n))
    for i, s in enumerate(states):
        for j, a in enumerate(s):
            if a < 3:
                other = list(s)
                other[j] += 1
                k = addr[tuple(other)]
                flip[i, k] = flip[k, i] = sqrt((3 - a) * (a + 1))
    m = 2 * np.array(states) - 3
    diag = (15 + m.sum(axis=1) ** 2 - 2 * (m**2).sum(axis=1)) / 2
    assert sum(diag == -33) == 20
    contrast = (m[:, 0] - m[:, 1]) / 6
    uniform = m.sum(axis=1) / 3
    return diag, flip, contrast, uniform


def main():
    diag, flip, contrast, uniform = matrix()
    print("g       scaled E0 cubic     gap/g^3     uniform/g^3   contrast weight   uniform weight")
    for g in (0.08, 0.04, 0.02, 0.01, 0.005):
        h = np.diag(diag) - g * flip
        values, states = eigh(h, subset_by_index=(0, 20))
        assert np.max(np.abs(h @ states - states * values)) < 1e-10
        gap = (values[1] - values[0]) / g**3
        far = (values[19] - values[0]) / g**3
        cubic = (values[0] + 33 + (9 / 4 + 6 / 16) * g**2) / g**3
        assert values[20] - values[19] > 3

        def bands(obs):
            w = np.abs(states[:, :20].T @ (obs * states[:, 0])) ** 2
            return w[1:5].sum(), w[5:19].sum(), w[19]

        c1, cm, cf = bands(contrast)
        u1, um, uf = bands(uniform)
        assert max(cm, cf, u1, um) < 1e-10
        print(f"{g:.3f}   {cubic:16.7f} {gap:11.7f} {far:15.7f} {c1:17.7f} {uf:16.7f}")
    assert abs(cubic + 9 / 8) < 0.02 and abs(gap - 3 / 8) < 0.001
    assert abs(far - 9 / 4) < 0.002 and abs(c1 - 3 / 5) < 0.001 and abs(uf - 1) < 0.001
    print("all spectral checks passed")


if __name__ == "__main__":
    main()
