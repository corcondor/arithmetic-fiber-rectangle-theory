"""Exact rational identities, two determinants and Cartier residues at p=7.
Requires SymPy. The final checks use the moving-denominator recursion.
"""
from pathlib import Path
import sys
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'sixth'))
from lift import ordinary, paths

z,y = sp.symbols('z y')
p = 7
X = -2*z*(z-3)**5*(z+1)/(3*(z-1)**3*(z+2)**4)
w = z*(z-3)**2*(z**2-2*z-2)/((z-1)**2*(z+2)**3)
V = -z*(z**3-z**2-z-3)/(3*(z-3)*(z-1)*(z+2)**2)
h = -z*(z-1)**2*(z+2)**2/((z-3)**2*(z-2))
A = 2*z**2*(z**4+z**3-2*z**2-z-1)/(3*(z-3)**5*(z+2)**3)
theta = z*(z-2)*(z-1)*(z**4+z**3-2*z**2-z-1)/((z-3)**8*(z+1)*(z+2))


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
    print('det low to high', [int(a)%p for a in got.all_coeffs()[::-1]])


def coeff(f,N):
    n,d=map(poly,sp.together(reduce_rat(f)).as_numer_denom())
    c=pow(int(d.nth(0)),-1,p)
    a=[]
    for i in range(N):
        a.append((int(n.nth(i))-sum(int(d.nth(j))*a[i-j]
                   for j in range(1,min(i,d.degree())+1)))*c%p)
    return a


def main():
    assert coeff(X,2)==coeff(w,2)==[0,3]
    assert all(reduce_rat(q)==0 for q in (
        D(X)-w,D(w)-V,2*X*D(V)-X-w*(V-1),
        (1-V)*A+2*X*D(D(A))-X*D(D(V)),theta-z*A/(X*h)))
    assert poly(z**2-2*z-2).gcd(poly(z**3-z**2-z-3)).degree()==0
    print('coordinate and static identities verified')
    determinant(2*w*h*h,2*w*h*h.diff(z)-(2*V+w*w/X)*h,1,
                (z-3)**3*(z-2)**3*(z+1),-3*(y-3)*(y-2)**4*(y**2-2*y-2))
    determinant(2*X*h*h,2*X*h*h.diff(z),1-V,
                (z-3)*(z-2)**3*(z-1)*(z+2)**2,-4*(y-3)**2*(y-2)**3*(y+1)*(y+2))
    psi=0
    for beta,order in ((3,8),(-1,1),(-2,1)):
        g=reduce_rat((z-beta)**order*theta/z)
        v=-coeff(g.subs(z,z+beta),order)[-1]%p
        print('beta',beta,'residue weight',v)
        psi+=v*z/(beta-z)
    a=coeff(psi,7)
    assert a==coeff(theta,6*49+1)[::49]
    krows=[]
    for k in range(1,7):
        g=coeff(z/X,k+1)
        power=1
        for j in range(k):
            power=sp.expand(power*sum(t*z**i for i,t in enumerate(g)))
            power=sum(int(t)%7*z**i for (i,),t in poly(power).terms() if i<=k)
        krows.append(coeff(psi*power,k+1)[k])
    print('limiting residues, k = 1,...,6',krows)
    assert krows==[0,2,4,3,2,6]
    mod=7**4
    b,cube=ordinary(6*7**4,mod)
    for k in range(1,7):
        r=[paths(k*7**a,mod,b,cube) for a in range(1,5)]
        assert all(x%7==krows[k-1] for x in r[1:])
        print('k',k,'S mod 2401, a = 1,...,4',r)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
