"""Exact rational certificates for the cubic tangents. Python and SymPy."""
import sympy as sp
if not __debug__:
    raise RuntimeError("Enable assertions")

z=sp.symbols("z")
X = -2*z*(z-3)**5*(z+1)/(3*(z-1)**3*(z+2)**4)
w = z*(z-3)**2*(z**2-2*z-2)/((z-1)**2*(z+2)**3)
K=w**3/X**2
def poly(q):
    return sp.Poly(q,z,modulus=7)
def reduce_rat(expr):
    n,d = map(poly,sp.together(expr).as_numer_denom())
    c = n.gcd(d)
    n,d = n.exquo(c),d.exquo(c)
    assert not d.is_zero
    return n.as_expr()/d.as_expr()
def fac(expr):
    a,b=reduce_rat(expr).as_numer_denom()
    return sp.factor(a,modulus=7)/sp.factor(b,modulus=7)
def cartier(r):
    a,b = map(poly,reduce_rat(r).as_numer_denom())
    return reduce_rat(sum(int(c)*z**(i//7) for (i,),c in (a*b**6).terms()
                           if i%7 == 0)/b.as_expr())
D=lambda f:reduce_rat(sp.diff(f,z)*X/sp.diff(X,z))
J=reduce_rat(z*sp.diff(X,z)/X)
columns=[]
for i in range(7):
    R=z**i
    F=D(R)
    G=D(F)
    H=D(G)
    columns.append([reduce_rat(2*K*(H+G)+F-R),reduce_rat(2*K*(3*G+2*F)+R),-R,F-R])
den=poly(1)
for col in columns:
    for a in col:
        den=den.lcm(poly(a.as_numer_denom()[1]))
print("den",fac(den.as_expr()))
def vector(f):
    num,d=map(poly,f.as_numer_denom())
    u=den.exquo(d)*num
    a=[0]*7
    for (j,),v in u.terms():
        a[j%7]+=v*z**(j//7)
    return sp.Matrix(a)
N,Z,T,U=[sp.Matrix.hstack(*(vector(c[k]) for c in columns)) for k in (0,1,2,3)]
def det(M):
    return poly(M.det(method="domain-ge"))
def deriv(M,V):
    u=poly(0)
    for k in range(7):
        NN=M.copy()
        NN[:,k]=V[:,k]
        u+=det(NN)
    return u.as_expr()
assert det(N).is_zero
r=deriv(N,T)
a=deriv(N,Z)

q=z**2-2*z-2
b=deriv(N,U)
assert reduce_rat(a/den.as_expr()-2*(z+2)*q/(z-3)**3)==0
assert reduce_rat(r/den.as_expr()+3*(z+2)**2/(z-3)**2)==0
assert reduce_rat(b/den.as_expr()-3*z*(z+3)*(z**2-z-3)/((z-3)**2*q))==0
assert reduce_rat(cartier((1+r/a)*J)-(1+r/a)*J)==0
def test(g,t,d1,d2):
    h=reduce_rat(cartier(g)-g)
    assert reduce_rat(h-d1)==0 and reduce_rat(cartier(h)-d2)==0
    assert reduce_rat(cartier(d2)+d2)==0
    print('r',t,'first',fac(h),'next',fac(d2),'anti-invariant OK')
test(reduce_rat((b/a)*J),1,-2*z**3/(3*(z+2)**2*q),z/q)
for r0 in [0,-1]:
    a,b=(3*r0**2+2*r0,-3*r0-1)
    cols=[reduce_rat(z**i+2*K*(a*z**i+b*D(z**i)+D(D(z**i)))) for i in range(7)]
    den=poly(1)
    for f in cols+[reduce_rat(K)]:
        den=den.lcm(poly(f.as_numer_denom()[1]))
    def vv(f):
        num,d=map(poly,f.as_numer_denom())
        u=den.exquo(d)*num
        a=[0]*7
        for (j,),v in u.terms():
            a[j%7]+=v*z**(j//7)
        return sp.Matrix(a)
    L=sp.Matrix.hstack(*(vv(c) for c in cols))
    V=sp.Matrix.hstack(*(vv(z**i) for i in range(7)))
    wvec=vv(reduce_rat(K))
    numer,denom=L.to_DM(domain=sp.GF(7).poly_ring(z)).inv_den()
    P=numer.to_Matrix()
    u=P*wvec
    o=-P*V*u
    denmi=denom.as_expr()
    for name,vec,dnm in [('U',u,denmi),('d',o,denmi**2)]:

        hg=reduce_rat(sum(poly(v).as_expr().subs(z,z**7)*z**i for i,v in enumerate(vec))/dnm.subs(z,z**7))
        g=cartier(reduce_rat(hg*J))
        if name=='U':
            assert reduce_rat(cartier(cartier(g))-cartier(g))==0
            if r0==-1:
                assert reduce_rat((cartier(g)-g).diff(z).subs(z,0)-3)==0
        elif r0==0:
            test(g,0,-3*z*(z-2)*(z-1)*(z+2)/((z-3)**2*(z+1)**2*q),-3*z/q)
        else:
            test(g,-1,z*(z+1)/(3*(z-1)**3),0)
print('structural stabilization OK')

# Exceptional prime in the t coefficient at X^1
w,v=[0,1],[0,1]
for i in range(2,15):
    w.append(sum((1-2*j)*v[j]*w[i-j] for j in range(1,i))%11)
    v.append(sum(j*w[j]*w[i+1-j] for j in range(1,i+1))%11)
u=sp.Poly(sum(c*z**i for i,c in enumerate(w[1:])),z,modulus=11)**3
A=[1]
for i in range(1,14):
    A.append(-sum(int(u.nth(j))*A[i-j] for j in range(1,i+1))%11)
assert (2*A[1]*A[12]-A[11]*A[2]-A[13])%11==8
print('p = 11 first winding OK')
