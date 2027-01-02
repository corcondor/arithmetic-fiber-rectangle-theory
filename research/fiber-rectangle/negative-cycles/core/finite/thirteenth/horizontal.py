"""Rational horizontal solutions. No series cutoff. Standard library."""
from dataclasses import dataclass
from itertools import zip_longest
p=0


def add(a,b):
    return [(x+y)%p for x,y in zip_longest(a,b,fillvalue=0)]


def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                c[i+j]+=x*y
    return [x%p for x in c]


def diff(a):
    return [i*x%p for i,x in enumerate(a) if i] or [0]


def cast(x):
    return x if isinstance(x,R) else R([x%p],[1])


@dataclass
class R:
    a:list
    b:list

    def __post_init__(self):
        assert any(self.b)

    def __neg__(self):
        return R([(-x)%p for x in self.a],self.b)

    def __sub__(self,z):
        return self+(-cast(z))

    def __rsub__(self,z):
        return cast(z)+(-self)

    def __add__(self,z):
        z=cast(z)
        return R(add(mul(self.a,z.b),mul(self.b,z.a)),mul(self.b,z.b))

    __radd__=__add__

    def __mul__(self,z):
        z=cast(z)
        return R(mul(self.a,z.a),mul(self.b,z.b))

    __rmul__=__mul__

    def __truediv__(self,z):
        z=cast(z)
        return self*R(z.b,z.a)

    def __pow__(self,n):
        assert n>=0
        z=cast(1)
        for _ in range(n):
            z=z*self
        return z

    def deriv(self):
        return R(add(mul(diff(self.a),self.b),mul(self.a,[-x for x in diff(self.b)])),mul(self.b,self.b))

    def at0(self):
        return self.a[0]*pow(self.b[0],-1,p)%p


def check(prime,r):
    global p
    p=prime
    t=R([0,1],[1])
    if p==5:
        X=t*(1-t)**2
        w=t*(1-3*t)
        z=2*(t-2)**2*(t-1)**2*(t**2-t+2)
    else:
        X=-2*t*(t-3)**5*(t+1)/(3*(t-1)**3*(t+2)**4)
        w=t*(t-3)**2*(t**2-2*t-2)/((t-1)**2*(t+2)**3)
        z=3*(t-1)**6*(t+1)**3*(t+2)**4*(t**2-2*t-2)**4*(t**3-t+2)*(t**4-2*t**3-2*t-2)
    assert X.at0()==w.at0()==0 and X.deriv().at0()==w.deriv().at0()!=0 and z.at0()==1
    def dx(a):
        return a.deriv()/X.deriv()
    def T(a):
        return r*a-X*dx(a)
    V=w*dx(w)
    Wcheck=w-X-w*V+2*X*w*dx(V)
    assert not any(Wcheck.a)
    y=w**3/X**2*z
    L=X*dx(z)-2*T(T(y+T(y)))
    assert not any(L.a)
    print('p,r',p,r,'initial terms and both rational differential identities OK')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    check(5,3)
    check(7,1)
