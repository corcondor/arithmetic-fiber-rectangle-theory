"""Differential-normalized quotients of the trace-zero cubic in F_41.

Use Y^2 = 4X^3 + A X + B. Check each map as a function, with ample
points to imply the cleared polynomial identity of degree at most nine.
"""
from math import comb, isqrt

p = 41


def f(E, x):
    a, b = E
    return (4*x**3 + a*x + b) % p


def inv(x):
    return pow(x, -1, p)


def invariants(E):
    a, b = E
    j = 1728*a**3*inv(a**3+27*b**2) % p
    assert sum(pow(f(E, x), 20, p) for x in range(p)) % p == 0
    T = [1]
    for _ in range(20):
        U = [0]*(len(T)+3)
        for i, c in enumerate(T):
            U[i] += c*b
            U[i+1] += c*a
            U[i+3] += 4*c
        T = [c % p for c in U]
    assert T[40] == 0 and T[39]
    return j, T[39]*inv(3) % p


def step(E, degree):
    a, b = E
    if degree == 2:
        u, = [x for x in range(p) if not f(E, x)]
        t, q = 3*u*u+a*inv(4), 0
    else:
        assert degree == 3
        # Y^2=4x^3+Ax+B and tangent of order three.
        u, = [x for x in range(p) if pow(f(E, x), 20, p) == 1
              and (3*x**4 + 6*a*inv(4)*x*x + 3*b*x - (a*inv(4))**2) % p == 0]
        t, q = 2*(3*u*u+a*inv(4)), f(E, u)
    t %= p
    assert t or q
    target = (a-20*t) % p, (b-28*(u*t+q)) % p
    for x in range(p):
        if x == u:
            continue
        v = inv(x-u)
        y = (x+t*v+q*v*v) % p
        r = (1-t*v*v-2*q*v**3) % p
        assert (r*r*f(E, x)-f(target, y)) % p == 0
    assert invariants(E)[1]*degree % p == invariants(target)[1]
    return target, u


def equivalent(E, D):
    a, b = E
    return any((a*k**4 % p, b*k**6 % p) == D for k in range(1, p))


def main():
    curves = []
    E = (27, 16)
    print("index | A B | j lambda | 3-root 2-root | 2-target A B j")
    for i in range(8):
        assert not any(equivalent(E, X) for X in curves)
        curves.append(E)
        a, b = E
        j, l = invariants(E)
        D, u = step(E, 3)
        Y, e = step(E, 2)
        print(i, "|", a, b, "|", j, l, "|", u, e, "|", *Y, invariants(Y)[0])
        assert l == 20*3**i % p
        E = D
    assert E == curves[0] and curves[7] == (0, 14)
    assert invariants(curves[7])[1] == comb(20, 13)*4**13*14**7*inv(3) % p == 34
    for i, E in enumerate(curves):
        target = step(E, 2)[0]
        assert equivalent(target, curves[(i+4) % 8])
    # Verify the whole list of rational short models of trace zero.
    all_models = {(a*k**4 % p, b*k**6 % p)
                  for a, b in curves for k in range(1, p)}
    direct = {(a, b) for a in range(p) for b in range(p)
              if (a**3+27*b*b) % p
              and sum(1 if s == 1 else -1 if s == 40 else 0
                      for s in (pow(f((a, b), x), 20, p) for x in range(p))) == 0}
    assert direct == all_models and len(direct) == 160
    print("trace-zero short models:", len(direct), "in", len(curves), "classes")
    assert step((27, 14), 2) == ((0, 37), 20)
    assert step((27, 16), 2) == ((8, 10), 3)
    # Scaling by c with c^2=19 Omega and Omega^2=3.
    c4 = 19**2*3 % p
    c6 = c4*19 % p
    c42 = pow(c4, 10, p)*19 % p
    assert (c4, c6, c42) == (17, 36, 34)
    assert (8*inv(c4)) % p == 27 and 13*c6*3 % p == 10
    assert (2*c42*3) % p == 40 and pow(c4, -21, p) == 12
    print("c^4, c^6/Omega, c^42/Omega:", c4, c6, c42)
    print("h/Omega=13, lambda/Omega=2, lambda^2=12")
    # A 3-primary return has a cyclic kernel. The chosen differential
    # selects x=1 mod 41, and rational 3-torsion selects x+y=0 mod 3.
    sol = []
    for y in range(-isqrt(3**8//41), isqrt(3**8//41)+1):
        h = 3**8-41*y*y
        for x in {-isqrt(h), isqrt(h)}:
            if x*x == h and x % p == 1 and (x+y) % 3 == 0 and y % 3:
                sol.append((x, y))
    assert sol == [(-40, -11)]
    print("eight-step return x+y*pi:", sol[0])


if __name__ == "__main__":
    main()
