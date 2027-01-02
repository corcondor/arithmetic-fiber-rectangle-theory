"""Exact Hensel certificate for m congruent to 1 modulo 3.

Run with Python 3.9+ and no external dependencies.
"""
from collections import defaultdict

if not __debug__:
    raise RuntimeError("Enable assertions.")

MOD = 3**7


class Laurent(dict):
    """Map exponent i to coefficient of w**i in (Z/3^7)[w,1/w]."""

    def __init__(self, a):
        if isinstance(a, int):
            a = {0: a}
        super().__init__((i, c % MOD) for i, c in a.items() if c % MOD)

    def __add__(self, b):
        out = defaultdict(int, self)
        for i, c in Laurent(b).items():
            out[i] += c
        return Laurent(out)

    __radd__ = __add__

    def __mul__(self, b):
        out = defaultdict(int)
        for j, d in Laurent(b).items():
            for i, c in self.items():
                out[i + j] += c * d
        return Laurent(out)

    __rmul__ = __mul__

    def __sub__(self, b):
        return self + (-1) * b

    def __rsub__(self, b):
        return b + (-1) * self

    def __pow__(self, n):
        if n < 0:
            raise ValueError(n)
        return Laurent(1) if n == 0 else self * (self ** (n - 1))

    def derivative(self):
        return Laurent({i - 1: i * c for i, c in self.items()})


def check(a, b):
    if Laurent(a) != Laurent(b):
        raise ArithmeticError(f"identity failed: {a} != {b}")


z = Laurent({1: 1, 0: -1})
x = z * (1 + z ** 3)
dx = x.derivative()
invw3 = Laurent({-3: 1})
error = 1 - invw3 * dx
invdx = invw3 * sum(error ** j for j in range(7))
check(dx * invdx, 1)


def partial(a):
    return invdx * a.derivative()


def D(a):
    return x * partial(a)



def split(a, p):
    r=[{} for _ in range(3)]
    for n,c in a.items():
        assert c%p==0
        q,i=divmod(n,3)
        r[i][3*q]=c//p%3
    return [Laurent(b) for b in r]

def digit(a):
    return Laurent({n:c%3 for n,c in a.items()})

def Wlift():
    w=1+z
    W=z*w*w
    d=w**3
    y=d-1
    for j in range(1,7):
        p=3**j
        V=W*partial(W)
        a,b,c=split(x-W+W*V-2*x*W*partial(V),p)
        # a + b*w + c*w^2 converted to z basis
        a,b,c=a+b+c,b+2*c,c
        f=(1-y)*a-y*b+y*(y-1)*c
        g=b-y*c
        h=a+(1-y)*c
        W+=p*digit(invw3*(f+z*g+z*z*h))
    V=W*partial(W)
    check(x-W+W*V-2*x*W*partial(V),0)
    return W

def Ures(m,U):
    f=2*m*m*(m+1)
    A=3*m*m+2*m
    C=3*m+1
    T=D(U)
    g=1-2*(A*U-C*(T+f*U*U)+D(T)+3*f*U*T+f*f*U**3)
    return K*g-U

def Ulift(m):
    w=1+z
    U=z*Laurent({-1:1})
    d=w**3
    for j in range(1,7):
        p=3**j
        a,b,c=split(Ures(m,U),p)
        i=a-b+d*c
        l=invw3*(a+(2*d-1)*b)-c
        h=invw3*(b-a)+c
        U+=p*digit(i+w*l+w*w*h)
    check(Ures(m,U),0)
    return U

def divz(a):
    b=defaultdict(int)
    for i in range(max(a)-1,min(a)-1,-1):
        b[i]=a.get(i+1,0)+b[i+1]
    r=Laurent(b)
    check(r*z,a)
    return r

def val(n):
    n%=MOD
    if not n:return 7
    r=0
    while n%3==0:n//=3;r+=1
    return r

d=1+z**3
invd=invw3*sum((1-invw3*d)**j for j in range(7))
W=Wlift()
K=divz(divz(W**3))*invd**2
check(invd*d,1)
delta=[]
print("m r_m(mod 2187) delta(n)(mod 729) least and greatest Laurent exponents")
for n in range(7):
    m=3*n+1
    U=Ulift(m)
    R=dx*invd*divz(U)
    d3=2*m*m*(m+1)*R[-1]-3*m-4
    assert d3%3==0
    delta.append(d3//3%729)
    print(m,R[-1],delta[-1],min(R),max(R))
    assert all(val(c)>val(i+1) for i,c in R.items() if i!=-1)
assert delta==[564,474,348,105,150,645,51]
assert [delta[3*j]//3%27 for j in range(3)]==[26,8,17]
for h in range(4):
    r=0
    for i in range(h):
        # A(q) through 3^5 from integer-valued Newton interpolation.
        from math import comb
        def A(q):
            row=delta
            value=0
            for k in range(7):
                value+=row[0]*comb(3*q,k)
                row=[y-x for x,y in zip(row,row[1:])]
            assert value%3==0
            return value//3%243
        r,=[r+u*3**i for u in range(3) if (A(r+u*3**i)+1)%3**(i+3)==0]
    print("h",h,"r",r,"m",*[1+9*(r+u*3**h) for u in range(1,9)])
print("PASS")
