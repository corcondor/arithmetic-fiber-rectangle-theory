"""Shape of the forcing, the two time quadratics, and the discrepancy bound."""
from sympy import symbols, diff, cancel, factor, binomial, expand, Poly, resultant, discriminant, Rational as R

y,z,p=symbols("y z p")
# y = u^(1/5), tau=(5/7)y^7, d/dtau=u^(-2/5) d/du
u,tau=y**5,5*y**7/7
def du(expr):
    return cancel(diff(expr,y)/(5*y**4))
def dt(expr):
    return cancel(diff(expr,y)/(5*y**6))
A=-3/y
B=1/(2*u)-3/(50*u**3)
assert cancel(2*du(A)*du(tau)+A*du(du(tau)))==0
assert cancel(du(du(A))-(2-4*u*B)*A)==0
assert cancel(6*A*du(tau)**2+2*u*A**2)==0
g=cancel((2*B-2*u*B**2-du(du(B)))/(A*du(tau)**2))
P=1250*z*z-9375*z+14553
Q=625*(z-1)**2+266
assert cancel(g*y**28+Q.subs(z,y**10)/3750)==0
assert cancel(dt(dt(g))*y**42+2*P.subs(z,y**10)/3125)==0
print("g =",factor(g))
print("g'' =",factor(dt(dt(g))))
print("disc(P),disc(Q),res =",discriminant(P,z),discriminant(Q,z),resultant(P,Q,z))
assert discriminant(P,z)==3**2*5**4*2689
assert discriminant(Q,z)==-2**3*5**4*7*19
assert resultant(P,Q,z)==2*3**3*5**8*11**2*37*227
# leading pole transformation: A/(tau-tau0)^2 at u=alpha
assert cancel(A/du(tau)**2+3/u)==0
simple=cancel(du(A)/du(tau)**2-A*du(du(tau))/du(tau)**3)
assert cancel(simple-9/(5*u**2))==0
# B_Q = 9/5+3*u*d(log(g_tau))/du, reduced along Q=0
v=cancel(simple*u**2+3*u*du(dt(g))/dt(g))
a,b=cancel(v+30-6*y**10/(y**10-1)).as_numer_denom()
q=Poly(Q.subs(z,y**10),y)
assert Poly(a,y).rem(q).is_zero
print("Q-pole simple coefficient times alpha^2: -30 + 6*z/(z-1)")

for n in (1,5):
    f=(p-n)/6
    m=(p*p-1)/6-1-2*f
    V=p*(p*p+p-5)/3
    extra=0 if n==1 else 4*(p-2*(f+1))
    cutoff=cancel((V+2-p-(2*p-2)*f-4*f*(p-2)-extra)/(2*p))
    gap=cancel(cutoff-m)
    assert gap==cancel((5*p+1)/(6*p) if n==1 else (p-15)/(6*p))
    print("p mod 6 =",n,"gap =",factor(gap))
# merged case. Loss of two regular sheets offset by two stronger lower bounds.
assert expand(2*(2*p-2*39)-2*(p-2*38)-2*(p-2))==0
assert min(39*a+7*d for a in range(1,14)for d in range(66)if (a+6*d)%227==0)==2*227
print("p=227: least charged weight over the common roots =",454)
# aggregate residue checks at infinity and ±alpha, with f=-n/6
for n in (1,5):
    f=-R(n,6)
    a=1-66*f/5-84*f/5-6
    b=-5+123*f-153*f
    if n==5:
        a+=2*(2-2*(5+1))
        b+=2*(4-2*(5+2))
    print("global checks for one copy of the -6 equilibrium:",n,a,b)
    assert a==b==0
