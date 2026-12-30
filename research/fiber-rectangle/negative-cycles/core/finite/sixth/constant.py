"""Finite Laurent lifts and the common 3-adic prefactor. Standard library."""
from collections import defaultdict


class Series:
    """Index (r,i) represents z^r d^i, where d=1+z^3."""
    mod = 3

    def __init__(self, values):
        if isinstance(values,int):
            values={(0,0):values}
        self.a={k:t%self.mod for k,t in values.items() if t%self.mod}

    def __add__(self,b):
        if isinstance(b,int):
            b=Series(b)
        out=defaultdict(int,self.a)
        for k,v in b.a.items():
            out[k]+=v
        return Series(out)

    __radd__=__add__

    def __neg__(self):
        return Series({k:-v for k,v in self.a.items()})

    def __sub__(self,b):
        return self+(-b)

    def __rsub__(self,b):
        return -self+b

    def __mul__(self,b):
        if isinstance(b,int):
            b=Series(b)
        out=defaultdict(int)
        for (r,i),x in self.a.items():
            for (s,j),y in b.a.items():
                if r+s>=3:
                    out[r+s-3,i+j+1]+=x*y
                    out[r+s-3,i+j]-=x*y
                else:
                    out[r+s,i+j]+=x*y
        return Series(out)

    __rmul__=__mul__

    def dz(self):
        out=defaultdict(int)
        for (r,i),x in self.a.items():
            if r==0:
                out[2,i-1]+=3*i*x
            else:
                out[r-1,i]+=(r+3*i)*x
                out[r-1,i-1]-=3*i*x
        return Series(out)

    def section(self,r):
        return Series({(0,i):x for (s,i),x in self.a.items() if s==r})

    def height(self):
        return max([0]+[1+abs(i) for r,i in self.a])


def experiment(limit):
    # Work mod the final power throughout. The corrections only need
    # to be right in their first significant ternary digit.
    Series.mod=3**limit
    z=Series({(1,0):1})
    y=z*z*z
    d=y+1
    x=z*d
    inv=Series({(0,-1):1})
    factor=Series(0)
    for _ in range(limit):
        factor=(1-3*y*factor)*inv
    assert not (factor*(1+4*y)-1).a

    def dx(a):
        return factor*a.dz()

    def solve_l(f):
        a,b,c=[f.section(i) for i in range(3)]
        return ((1-y)*a-y*b+y*(y-1)*c+z*(b-y*c)+z*z*(a+(1-y)*c))*inv

    def solve_k(f):
        return f-y*f.section(2)

    def rw(w):
        v=w*dx(w)
        return w-x-w*v+2*x*w*dx(v)

    def rc(w,c):
        b=w
        for _ in range(3):
            b=w*dx(b)
        return c+2*dx(w*w*w*dx(c))-b

    def red(f,p):
        return Series({k:x%p for k,x in f.a.items()})

    def residue(f):
        return sum(x for (r,i),x in f.a.items() if i<0)

    w=z-z*z+y
    c=Series(0)
    previous=0
    for m in range(1,limit+1):
        p=3**m
        if m>1:
            w=red(w-solve_l(rw(w)),p)
        c=red(c-solve_k(rc(w,c)),p)
        assert not red(rw(w),p).a and not red(rc(w,c),p).a
        if m>=3:
            assert 2*w.height()<=p and c.height()<=3*p
        r=red((c*(1+4*y)*inv).section(0),p)
        assert sum(r.a.values())%p==0
        number=residue(r)*pow(4,-1,p)%p
        assert number%(p//3)==previous
        if m>=3:
            assert number%27==18
        print('m',m,'modulus',p,'heights',w.height(),c.height(),'common factor',number)
        previous=number


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    experiment(16)
