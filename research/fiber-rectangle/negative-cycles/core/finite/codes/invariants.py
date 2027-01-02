"""Three points 0, u, u+v on a line: S_3 invariants and the Weierstrass dictionary."""
import sympy as sp
u, v, t = sp.symbols('u v t')
D = u**2 + u*v + v**2
V = u*v*(u + v)
W = (2*u + v)*(u - v)*(u + 2*v)
assert sp.expand(4*D**3 - W**2 - 27*V**2) == 0
# centred roots e1+e2+e3 = 0 of 4X^3 - g2 X - g3
m = (0 + u + (u + v)) / 3
e = [0 - m, u - m, u + v - m]
g2 = sp.expand(-4*(e[0]*e[1] + e[0]*e[2] + e[1]*e[2]))
g3 = sp.expand(4*e[0]*e[1]*e[2])
assert sp.expand(g2 - sp.Rational(4, 3)*D) == 0
assert sp.expand(g3 + sp.Rational(4, 27)*W) == 0
disc = sp.expand(g2**3 - 27*g3**2)
assert sp.expand(disc - 16*V**2) == 0
assert sp.simplify(1728*g2**3/disc - 256*D**3/V**2) == 0
# the three transpositions of the points
swaps = [{u: -u, v: u + v}, {u: u + v, v: -v}, {u: -v, v: -u}]
for sw in swaps:
    assert sp.expand(D.subs(sw, simultaneous=True) - D) == 0
    assert sp.expand(V.subs(sw, simultaneous=True) + V) == 0
    assert sp.expand(W.subs(sw, simultaneous=True) - W) == 0
# Legendre form
lam = sp.symbols('lam')
assert sp.simplify((256*D**3/V**2).subs({u: lam, v: 1 - lam})
                   - 256*(lam**2 - lam + 1)**3/(lam**2*(1 - lam)**2)) == 0
# linear relations among the double brackets P_{p,q}, p+q = w, versus cusp forms
def P(k, l):
    X, Y, Z = u**2, v**2, (u + v)**2
    return sp.expand(X**k*Z**l - X**l*Z**k + Y**k*(X**l - Z**l) - Y**l*(X**k - Z**k))
assert sp.expand(P(1, 2) - V*W) == 0
def cusp(w):
    if w % 2 or w < 12: return 0
    return w // 12 - (1 if w % 12 == 2 else 0)
rows = []
for w in range(8, 42, 2):
    pairs = [(k, (w - 2)//2 - k) for k in range(1, (w - 2)//4 + 1) if k < (w - 2)//2 - k]
    polys = [sp.Poly(P(k, l), u, v) for k, l in pairs]
    mons = sorted({m for p in polys for m in p.monoms()})
    M = sp.Matrix([[p.coeff_monomial(m) for m in mons] for p in polys])
    rel = len(pairs) - M.rank()
    m = (w - 8)//2
    assert rel == len(pairs) - (m//3 + 1) == cusp(w)
    rows.append((w, len(pairs), rel, cusp(w)))
print("4 D^3 - W^2 = 27 V^2")
print("g2 = 4D/3, g3 = -4W/27, g2^3 - 27 g3^2 = 16 V^2, j = 1728 g2^3/(g2^3 - 27 g3^2) = 256 D^3/V^2")
print("D, W invariant and V anti-invariant under the three transpositions")
print("phi = P_{3,5} = V W")
print("weight, brackets, relations, dim S_w(SL_2(Z)):")
for r in rows: print("  ", *r)
print("OK")
