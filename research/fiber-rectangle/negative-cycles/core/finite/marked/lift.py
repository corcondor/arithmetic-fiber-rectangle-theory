"""A 16-step cycle of actual marked curves. The 8-step map swaps the marks."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "trace41"))
from cycle import p, inv, step, invariants  # noqa: E402


# x+y*Omega, Omega^2=3
def add(u, v):
    return (u[0]+v[0]) % p, (u[1]+v[1]) % p


def mul(u, v):
    a, b = u
    c, d = v
    return (a*c+3*b*d) % p, (a*d+b*c) % p


def scale(t, u):
    return t*u[0] % p, t*u[1] % p


def inverse(u):
    x, y = u
    return scale(inv(x*x-3*y*y), (x, -y))


def marks(E):
    a, _ = E
    _, u = step(E, 2)
    x = -u*inv(2) % p
    out = {(x, y) for y in range(1, p) if (12*y*y+3*u*u+a) % p == 0}
    assert len(out) == 2
    return out


def next_mark(E, x):
    a, b = E
    F, u = step(E, 3)
    v = inverse(add(x, (-u, 0)))
    t = 2*(3*u*u+a*inv(4))
    q = 4*u**3+a*u+b
    x1 = add(x, add(scale(t, v), scale(q, mul(v, v))))
    assert x1 in marks(F)
    return F, x1


def main():
    E = E0 = (27, 16)
    x = x0 = min(marks(E))
    seen = set()
    names = {1: 32, 3: 0, 5: 3, 7: 28}
    base = []
    print("i A B j x0 x1 ray_exponent lattice_exponent")
    for i in range(16):
        assert (E, x) not in seen
        seen.add((E, x))
        j = invariants(E)[0]
        b = (-3*i) % 16
        k = (7+2*b) % 16
        assert j == names[min(k, 16-k)]
        base.append((int(j == 32)-int(j == 28), int(j == 0)-int(j == 3)))
        print(i, *E, j, *x, b, k)
        if i == 4:
            c = 26
            assert (E[0]*inv(c**4) % p, E[1]*inv(c**6) % p) == (8, 10)
            assert 2*c % p == 11
        if i == 8:
            assert E == E0 and x == (x0[0], -x0[1] % p)
        E, x = next_mark(E, x)
    assert (E, x) == (E0, x0)
    assert 11**2+41 == 2*3**4
    assert (11**2-41, 22) == (2*40, 2*11)
    for i, (s, t) in enumerate(base):
        left, right = base[i-1], base[(i+1) % 16]
        assert tuple(-u-v for u, v in zip(left, right)) == (s+t, s-t)
        assert base[(5-i) % 8] == (s, t) and base[(i+4) % 8] == (-s, -t)
    print("Gram for 8 rows:",
          sum(x*x for x, y in base[:8]), sum(x*y for x, y in base[:8]),
          sum(y*y for x, y in base[:8]))
    print("negative adjacency: (1,1),(1,-1)")


if __name__ == "__main__":
    main()
