# All-order formal WKB for  y''' + (q/3 + a) y' + (lam^3 + 1/3 + b) y = 0,  y = exp(int p dq),
# p = -lam + sum_{k>=1} p_k lam^-k.  Checks the recursion and which p_k are total derivatives.
import sympy as sp
q, e = sp.symbols('q e')
a = sp.Function('a')(q); b = sp.Function('b')(q)
N = 7
P = [None, (q/3 + a)/3]
c2 = lambda n: sum(P[i]*P[n-i] for i in range(1, n))
c2d = lambda n: sum(P[i]*sp.diff(P[n-i], q) for i in range(1, n))
c3 = lambda n: sum(P[i]*P[j]*P[n-i-j] for i in range(1, n) for j in range(1, n-i))
P.append(sp.diff(P[1], q) - (sp.Rational(1, 3) + b)/3)
for n in range(1, N-1):
    P.append(sp.expand(sp.diff(P[n+1], q) + c2(n+1)
             - (sp.diff(P[n], q, 2) + 3*c2d(n) + c3(n) + (q/3 + a)*P[n])/3))
p = -1/e + sum(P[k]*e**k for k in range(1, N+1))
res = sp.expand(sp.diff(p, q, 2) + 3*p*sp.diff(p, q) + p**3 + (q/3 + a)*p + e**-3 + sp.Rational(1, 3) + b)
res = sum(sp.simplify(res.coeff(e, k))*e**k for k in range(-3, N-1))
print('Riccati residual through lam^-%d:' % (N-2), res)
def vd(f, u):      # variational derivative: zero for both a and b  <=>  f is a total derivative
    return sp.simplify(sum((-1)**j*sp.diff(sp.diff(f, sp.Derivative(u, (q, j)) if j else u), q, j) for j in range(0, 2*N)))
for k in range(1, N+1):
    exact = vd(P[k], a) == 0 and vd(P[k], b) == 0
    print('p_%d: %s%s' % (k, 'total derivative' if exact else 'not a total derivative',
          ('   = ' + str(sp.factor(P[k]))) if k <= 3 else '   (%d terms)' % len(sp.Add.make_args(P[k]))))
