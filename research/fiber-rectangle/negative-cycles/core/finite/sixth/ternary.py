"""Check the two rational-function identities modulo 27.
Run python -B ternary.py, Python 3.10+, standard library only.
"""
from math import comb, gcd

MOD = 27


class Poly:
    """Polynomials modulo 27 with coefficient at degree i in entry i."""
    def __init__(self, a):
        c = [x % MOD for x in a]
        while c and not c[-1]:
            c.pop()
        self.c = c

    def __add__(self, other):
        t = [0]*max(len(self.c), len(other.c))
        for a in (self.c, other.c):
            for i,x in enumerate(a):
                t[i] += x
        return Poly(t)

    def __mul__(self, other):
        if isinstance(other, int):
            return Poly([other*x for x in self.c])
        t = [0]*(len(self.c)+len(other.c))
        for i,x in enumerate(self.c):
            for j,y in enumerate(other.c):
                t[i+j] += x*y
        return Poly(t)

    __rmul__ = __mul__

    def dz(self):
        return Poly([i*x for i,x in enumerate(self.c)][1:])


class Rat:
    """Rational functions with unit denominators at z=0."""
    def __init__(self, a, b=Poly([1])):
        self.a = a
        self.b = b
        assert b.c[0] == 1

    def __add__(self, t):
        return Rat(self.a*t.b + self.b*t.a, self.b*t.b)

    def __mul__(self, t):
        if isinstance(t,int):
            return Rat(self.a*t, self.b)
        return Rat(self.a*t.a, self.b*t.b)

    __rmul__ = __mul__

    def dx(self):
        # x=z(1+z^3). The derivative dx/dz has constant term 1.
        a,b=self.a,self.b
        return Rat(a.dz()*b + (-1)*a*b.dz(), b*b*Poly([1,0,0,4]))

    def equal(self,t):
        return (self.a*t.b + (-1)*t.a*self.b).c == []


def identities():
    d = Poly([1,0,0,1])
    x = Rat(Poly([0,1])*d)
    w = Rat(Poly([0,1,26,10,17,7,14,7,26,13]), d*d)
    c = Rat(Poly([0,1,6,0,5,12,18,4,24,9]), d*d*d)
    v = w*w.dx()
    assert w.equal(x + w*v + (-2)*x*w*v.dx())
    b = w
    for _ in range(3):
        b = w*b.dx()
    assert b.equal(c + 2*(w*w*w*c.dx()).dx())
    # d has only terms of degree divisible by 3, so project numerator only.
    numerator = c.a*Poly([1,0,0,4])
    kept = Poly([v if i%3==0 else 0 for i,v in enumerate(numerator.c)])
    assert kept.c == (Poly([0,0,0,0,0,0,18,0,0,9])*d).c
    print('W, C and the projection checked as polynomial identities modulo 27.')


def test(limit=486):
    # Direct path recurrence in ordinary coordinates, without the mod 27 lifts.
    w = [0,1]
    square = [0,0]
    cube = [0,0]
    for j in range(2,limit+3):
        square.append(sum(w[i]*w[j-i] for i in range(1,j))%54)
        cube.append(sum(w[i]*square[j-i] for i in range(1,j))%27)
        coeff = sum(w[j+1-i]*i*(3-2*i)*square[i] for i in range(2,j+1))
        assert coeff%2 == 0
        w.append((coeff//2)%27)
    b = w
    for _ in range(3):
        b = [sum(w[j+1-i]*i*b[i] for i in range(1,j+1))%27
             for j in range(limit+1)]
    for n in range(27,limit+1,27):
        q=1
        while n%(3*q)==0:
            q *= 3
        if 9*n>q*q:
            continue
        c = [0]
        coef = [0]
        for i in range(1,n):
            g = gcd(i*i,n-i)
            coef.append((i*i//g)*pow((n-i)//g,-1,27)%27)
        for j in range(1,n+1):
            c.append(b[j]+2*(j+1)*sum(
                coef[i]*c[i]*cube[j-i+2] for i in range(1,j)))
            c[j] %= 27
        value = c[n]
        m = n//9
        predicted = 9*(-1)**(m-1)*comb(4*m-1,m-1)%27
        assert value == predicted
        print('n', n, 'ordinary path evaluation modulo 27', value)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    identities()
    test()
