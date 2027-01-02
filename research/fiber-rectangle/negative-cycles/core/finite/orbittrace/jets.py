"""Characteristic-zero checks for coefficients in the local and global proofs."""
from sympy import Integer, Rational, symbols, cancel, factor, discriminant, expand, diff
from sympy import series, resultant, Matrix

z,r=symbols("z r")
a=[Integer(-3)]
B=[Integer(-2)]
C=[Integer(-4)]
F=[Integer(1)]
P=1250*z*z-9375*z+14553
for j in range(1,7):
    rhs=2*((z*a[j-2] if j>1 else 0)
           -sum(a[i]*a[j-i] for i in range(1,j))
           -sum(a[i]*a[j-1-i] for i in range(j)))
    if j==6:
        assert not expand(-rhs+3*P/3125)
        break
    a.append(factor(rhs/((j-6)*(j+1))))
    B.append(factor((j*a[j]-sum(a[j-i]*B[i] for i in range(1,j)))/(-3)))
    C.append(factor((2*z if j==2 else 0)-sum(B[i]*B[j-i] for i in range(j+1))))
    out=factor(sum((i*(i-1)*B[j-i]+i*C[j-i]+4*r*a[j-1-i])*F[i] for i in range(j)))
    if j!=5:
        F.append(factor(-out/(j*j*(j-5))))
x=out.subs(r,-Rational(1,6))
assert not expand(x-(9137-2250*z)/2160)
assert discriminant(P,z)==3**2*5**4*2689
assert resultant(x,P,z)==-Rational(36757675,11664)
print("finite: row 6 =",factor(-rhs))
print("finite: row 5 =",factor(x))
Z=symbols("Z")
assert expand(Z*(Z-1)*(Z-2)-3*Z*(Z-1)-9*Z+4)==Z**3-6*Z**2-4*Z+4
assert discriminant(Matrix([[3,1],[24,4]]).charpoly(Z).as_expr(),Z)==97
print("zero: eigenvalue discriminant = 97")

Q,t,a2,y2=symbols("Q t a2 y2")
L=1+Q**2
c=(1+L**2)/2
V=1/(1+Q*t)
A=symbols('A')
E=2*L**2*A-2*(1+Q*t)*A**2-c*diff(V,t,2)+2*(A-c*V)+2*(1+Q*t)*(A-c*V)**2
assert cancel(E-2*c*(c-1)*V+2*c*Q**2*V**3)==0
assert series(cancel(E),Q,0,4).removeO().expand()==4*t*Q**3
Z0=-3+a2*Q**2
S=-9*Q/5
W=L**2*Z0-Q*S
Y=-Rational(18,5)+y2*Q**2
old=W/L**2+Rational(7,6)*Y/L**4
new=-W+2*c*Z0+Rational(7,6)*(Y-3*c*(W-Q*S+9*Q**2)+3*c**2*Z0)
delta=series(new-old,Q,0,3).removeO().expand()
assert delta==-54*Q**2
print("reflection: centre RHS difference through order 2 =",delta)
assert 54+192==246
print("reflection: sum = 246")
pairs=[(p,k,l) for p in range(1,1362,6) if p%227
       for k in range(227) if not (79+k*p)%1362
       for l in range(227) if not (19+l*p)%1362]
assert pairs==[(61,155,89),(325,71,155),(565,77,53),(877,149,191)]
print("conditional classes:",pairs)
for delta in (0,1):
    vals=sorted((25 if delta else 5)*pow(k,-1,66)*(1 if delta else -1)%66 for k in (1,7))
    assert vals==([13,25] if delta else [37,61])
    print("no finite nonzero pole: delta",delta,"p mod 66",vals)

p=symbols("p")
d=[p+2,p+3,5*p-2]
h=[1,1,p+2]
T=symbols("t1:4")
x,y=(sum(a*b for a,b in zip(v,T)) for v in (d,h))
vol=x**3/36-(x+y)**3/72+y**3/6
m=diff(vol,*T).expand()
assert not expand(m-p*(p**2+p-5)/3)
print("mixed volume =",factor(m))
for i in [1,5]:
    f=(p-i)/6
    limit=cancel(((m+2-(2*p-2)*f)/p-1)/2)
    gap=cancel(limit-((p*p-1)/6-1))
    assert cancel(gap-((p+5)/(6*p) if i==1 else (5*p+1)/(6*p)))==0
    print("p mod 6",i,"gap to new integer bound",factor(gap))
