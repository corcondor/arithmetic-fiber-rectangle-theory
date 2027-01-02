"""Finite rational identities for the two branches at 7. Python 3, SymPy."""
import sympy as sp
if not __debug__:
    raise RuntimeError('Enable assertions')
z,y = sp.symbols('z y')
p = 7
X = -2*z*(z-3)**5*(z+1)/(3*(z-1)**3*(z+2)**4)
w = z*(z-3)**2*(z**2-2*z-2)/((z-1)**2*(z+2)**3)
V = -z*(z**3-z**2-z-3)/(3*(z-3)*(z-1)*(z+2)**2)
h = -z*(z-1)**2*(z+2)**2/((z-3)**2*(z-2))


def poly(q):
    return sp.Poly(q,z,modulus=p)


def reduce_rat(expr):
    n,d = map(poly,sp.together(expr).as_numer_denom())
    c = n.gcd(d)
    n,d = n.exquo(c),d.exquo(c)
    assert not d.is_zero
    return n.as_expr()/d.as_expr()


def D(f):
    return reduce_rat(h*sp.diff(f,z))


def determinant(a,b,c,den,target):
    # Matrix for den*(a*d^2+b*d+c) on 1,z,...,z^6 over F_7(y).
    m = sp.zeros(7)
    r = []
    for f in (a,b,c):
        n,d = map(poly,sp.together(reduce_rat(den*f)).as_numer_denom())
        r.append(n.exquo(d))
    for i in range(7):
        f = poly(z**i)
        u = r[0]*f.diff().diff()+r[1]*f.diff()+r[2]*f
        for (j,),v in u.terms():
            m[j%7,i]+=v*y**(j//7)
    got=sp.Poly(m.det(method="domain-ge"),y,modulus=p)
    assert got == sp.Poly(target,y,modulus=p)


def cartier(r):
    a,b = map(poly,reduce_rat(r).as_numer_denom())
    return reduce_rat(sum(int(c)*z**(i//7) for (i,),c in (a*b**6).terms()
                           if i%7 == 0)/b.as_expr())


q = z**2-2*z-2
K = w**3/X**2
U0 = (2*z*(z+3)*(z**2-3*z-1)*(z**2-z+3)*(z**5+z**4+z**2-2*z-2)
      *(z**8+3*z**7+z**6+z**5+3*z**2-z-3)
      /(3*(z-3)**9*(z+1)**7*(z+2)**4))
Um = (-z*(z**2+2)*(z**3+3*z**2-z-1)
      *(z**8+3*z**7-z**6+3*z**5+z**4+3*z**3-z**2-z+3)
      /(2*(z-1)**10*(z+1)*(z+2)**3))
psi0 = -3*z**2/((z-3)*(z+1)*(z+2))
psim = -2*z/((z-1)*(z+2))
rat = reduce_rat
assert rat(D(X)-w) == rat(D(w)-V) == rat(2*X*D(V)-X-w*(V-1)) == 0
print("W, V, X identities OK")
delta = (y-3)*(y-2)**3*q.subs(z,y)
determinant(2*w*h**2,2*w*h*h.diff(z)-(2*V+w**2/X)*h,1,
            (z-3)**3*(z-2)**3*(z+1),-3*delta*(y-2))
beta = (w*D(V)-V**2/2)/X
for t,U,den,target,psi,weights in (
        (0,U0,(z-3)**3*(z-2)**3,-delta,psi0,(4,1,0,5,4)),
        (-1,Um,(z-3)**4*(z-2)**3*(z+1)**2*(z+2),
         3*delta*(y-1)**2*(y+1)*(y+2),psim,(2,3,0,1,1))):
    B = V+3*t*w**2/X
    C = 1+2*(3*t*t+2*t)*K
    determinant(2*w*h**2,2*w*h*h.diff(z)-2*B*h,C,den,target)
    assert rat(2*w*D(D(U))-2*B*D(U)+C*U-K) == 0
    theta = rat(z*U*X.diff(z)/X)
    phi = rat(theta*beta*X**(-t)/K)
    expected = sum(v*z/(b-z) for b,v in zip((1,-1,2,-2,3),weights))
    assert rat(cartier(cartier(theta))-expected) == 0
    assert rat(cartier(cartier(phi))-psi) == rat(cartier(psi)-psi) == 0
    if t == 0:
        a,b = map(poly,cartier(phi).as_numer_denom())
        assert rat(cartier(phi)-z*(z-2)/(2*(z-3)**2*(z+1)*(z+2))) == 0
        print("one-step psi", sp.factor(a.as_expr(),modulus=7)/sp.factor(b.as_expr(),modulus=7))
    print(f"t={t} determinants, U, Cartier identities OK")
    print("negative residues at 1,-1,2,-2,3", weights)
Y = z/X
assert rat(cartier(cartier(psi0*Y/z))-cartier(psi0*Y/z)) == 0
assert rat(cartier(psi0*Y/z)).subs(z,0) == 0
assert rat(rat(cartier(psi0*Y/z)).diff(z).subs(z,0)-5*2) == 0
assert rat(rat(Y).subs(z,0)-5) == 0
F = z*(1-z)/(1+z/2)**2
J = z*F.diff(z)/F
R = z/(1+z)
assert rat(psim-J*R) == rat(2*z*R.diff(z)-J*R*(2*R-1)*(R-2)) == 0
print("two-digit family and differential equation OK")

J0 = rat(z*X.diff(z)/X)
P0 = -3*z**2*(z-3)*(z-1)*(z+1)*(z+2)*(z**3+z**2-z-2)/((z-2)**3*q**3)
assert rat(z*rat(psi0/J0).diff(z)/J0-P0) == 0
print("rational derivative for the gap bound OK")
