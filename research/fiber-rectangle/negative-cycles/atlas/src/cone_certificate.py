"""Integer-polynomial certificates for ALL n >= 4. No external libraries.

Ordinary polynomial degrees used below:
  Q,R,S planes: 2+3+4=9, or 11 after multiplication by X*Y.
  T comparison: <=5. Eight-variable lower-bound certificate: <=5.
Nonnegative Newton coefficients prove a polynomial is nonnegative on N^d.
Run with normal Python, without -O.
"""
from functools import lru_cache
from itertools import product, combinations_with_replacement
from k4 import (point, four, balanced as bal, det, cross, minus, special,
                transform, vectors)
if not __debug__:
    raise RuntimeError("Certificates require assertions enabled")


@lru_cache(None)
def qrs(n):
    return tuple(point(bal(n,k)) for k in (2,3,4))


def first_differences(row):
    out = []
    while row:
        out.append(row[0])
        row = [tuple(b-a for a,b in zip(v,w)) for v,w in zip(row,row[1:])]
    return out


def certify1(f,n,step,degree):
    vals = first_differences([f(n+step*i) for i in range(degree+2)])
    assert not any(vals[-1])
    assert all(min(v)>=0 for v in vals), (n, step, vals)
    return vals


def geometry(n):
    q,r,s = qrs(n)
    return (q[0], q[2], cross(q,r)[2], cross(r,s)[2], cross(q,s)[2],
            -det(q,r,s), cross(minus(r,q),minus(s,q))[2])


def bottom(n):
    sp = special(n)
    t,s = point(*sp['T']), point(*sp['S'])
    x,y = sp['T']
    assert sum(x)-sum(y)==(n+4)%8-4
    assert s[:2]==t[:2]
    return (s[2]-t[2], (3*(n*n-4*n+1)+4)*t[1]-n*t[2])


def slack(n,p):
    q,r,s = qrs(n)
    return -det(q,r,p), -det(r,s,p)


def relaxed(X,Y,k,l):
    x,y = bal(X,k), bal(Y,l)
    t,b = four(x)
    u,c = four(y)
    a,d = sum(t),sum(u)
    n = X+Y
    C,D,Z = point(x,y)
    true_cross = a*d - sum(i*j for i,j in zip(t,u))
    # At multiples of a fixed residue, this is a polynomial, including X=1, etc.
    top = X*Y*(Z+true_cross) - b*d*Y - c*a*X
    assert top>=X*Y*Z
    return slack(n,(X*Y*C, X*Y*D, top))


def certify2(X,Y,k,l):
    # Total degree <=11. A 13 by 13 table supplies a redundant row and column.
    grid = [first_differences([relaxed(X+12*i,Y+12*j,k,l)
                               for j in range(13)]) for i in range(13)]
    for j in range(13):
        for i,v in enumerate(first_differences([r[j] for r in grid])):
            assert i+j<=11 or not any(v)
            assert min(v)>=0, (X,Y,k,l,i,j,v)


def upper():
    for n in range(4,16):
        v = certify1(geometry,n,12,9)
        assert min(v[0][:-1])>0
        assert v[0][-1]>0 or (n==4 and v[1][-1]>0)
        for k in range(1,5):
            certify1(lambda m: slack(m,point(bal(m,k))),n,12,9)
    print("Projection, signs, pure upper bounds: 12 residues, 48 pure families OK")
    for n in range(4,11):
        for v in vectors(n):
            assert min(slack(n,transform(v,n)))>=0
    print("Exact small cases 4..10 OK")
    cases=0
    for s,t in product(range(1,13), repeat=2):
        # X,Y >= 1. If s+t<11, at least one quotient must be positive.
        starts = [(s+12,t),(s,t+12)] if s+t<11 else [(s,t)]
        for X,Y in starts:
            for k,l in product(range(1,5),repeat=2):
                certify2(X,Y,k,l)
                cases+=1
    assert cases==3024
    print("Relaxed upper bounds for n>=11:",cases,"base grids OK")


# Sparse polynomials in eight variables. A monomial has base-8 digits e_i
# encoding its exponents. Total degree <= 5 here, so addition of keys is safe.
class Poly(dict):
    def __init__(self,obj):
        if isinstance(obj,int):
            obj = {0:obj}
        super().__init__((k,v) for k,v in obj.items() if v)

    def __add__(self,other):
        if isinstance(other,int):
            other = Poly(other)
        z = self.copy()
        for k,v in other.items():
            z[k]=z.get(k,0)+v
        return Poly(z)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k:-v for k,v in self.items()})

    def __sub__(self,other):
        return self + (-other)

    def __rsub__(self,other):
        return (-self) + other

    def __mul__(self,other):
        if isinstance(other,int):
            return Poly({k:v*other for k,v in self.items()})
        z = {}
        for i,a in self.items():
            for j,b in other.items():
                z[i+j]=z.get(i+j,0)+a*b
        return Poly(z)

    __rmul__ = __mul__

    def __pow__(self,k):
        z=Poly(1)
        for _ in range(k):
            z=z*self
        return z

    def falling(self):
        # x^i = sum_j S(i,j) (x)_j.  S are Stirling numbers of the second kind.
        S = [[1]+[0]*5]
        for d in range(1,6):
            S.append([0]+[S[-1][j-1]+j*S[-1][j] for j in range(1,6)])
        p=self
        for i in range(8):
            z={}
            for k,v in p.items():
                power=k>>(3*i)&7
                for j in range(power+1):
                    h=k-((power-j)<<(3*i))
                    z[h]=z.get(h,0)+v*S[power][j]
            p=Poly(z)
        return p


def gap_moments(a,b,c,d):
    t,p,r = a+2*b+c, a+c, a-c
    return a+2*b+3*c+4*d, [t*t,p*p,r*r], t*p*r


def lower_poly(v):
    X,t,Bx=gap_moments(*v[:4])
    Y,u,By=gap_moments(*v[4:])
    n=X+Y
    A,B=sum(t)+sum(u),Bx+By
    i,j,k = (a-b-X+Y for a,b in zip(t,reversed(u)))
    D=n**3-n*A+2*B
    Z=3*n**2*(n*n-4*n+1)-2*(n*n-5*n+1)*A-12*B+i*j+i*k+j*k
    return n*Z-(3*(n*n-4*n+1)+4)*D


def lower():
    for n in range(4,12):
        v = certify1(bottom,n,8,5)
        assert v[0][0]>0 or (n in (4,5) and v[1][0]>0)
    print("Near-uniform bottom: 8 residues OK")
    total=0
    for i,j in combinations_with_replacement((0,1,2,4,5,6),2):
        v = [Poly({1<<(3*h):1}) for h in range(8)]
        v[7] = v[7]+v[3]     # choose the smaller minimum on the first side
        v[i] = v[i]+1
        v[j] = v[j]+1
        p=lower_poly(v).falling()
        assert min(p.values())>=0, (i,j)
        total+=len(p)
    print("Other lower bounds: 21 orthants,",total,"positive coefficients, no negative ones")


if __name__=="__main__":
    lower()
    upper()
