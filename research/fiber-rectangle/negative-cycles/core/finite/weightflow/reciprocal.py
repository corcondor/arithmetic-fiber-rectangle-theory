"""Recover the series from Lie integers by deletion and certify a 1/pi identity.
All endpoint computations use fixed-point integer intervals. No pi input.
"""
from functools import cache
from math import factorial, isqrt
from moving import plain_period, catalan
from check import recurrence

if not __debug__:
    raise RuntimeError("Keep assertions enabled")


def modified(m,F):
    """Depth m, exponent pair (2,4). Omitted input coefficients are zero."""
    def product(a,b):
        return tuple(sum(a[i]*b[j-i] for i in range(j+1)) for j in range(m))

    def diff(a,b):
        return tuple(u-v for u,v in zip(a,b))

    @cache
    def gap(i,j):
        a=tuple((j**(k+1)-i**(k+1))*(F[k] if k<len(F) else 0) for k in range(m))
        return product(a,a)

    @cache
    def evaluate(p):
        if len(p)==2:
            a=gap(*p)
            return product(a,a)
        sq=[gap(p[0],p[-1])]+[gap(i,j) for i,j in zip(p,p[1:])]
        ans=[0]*m
        for j in range(len(p)):
            v=diff(sq[j],sq[(j+1)%len(p)])
            w=evaluate(p[:j]+p[j+1:])
            for k,a in enumerate(product(v,w)):
                ans[k]+=a
        return tuple(ans)
    ans=evaluate(tuple(range(m+1)))
    assert not any(ans[:-1])
    evaluate.cache_clear()
    return ans[-1]


def reconstruct(indices):
    A=[1,1]
    assert indices[3]%576==0
    A.append(indices[3]//576-1)
    for m in range(5,max(indices)+1):
        H,r=divmod(12*(3*m-4)*factorial(m-1)**2*factorial(m+1),m)
        assert r==0
        b=modified(m,tuple(A))
        v,r=divmod(b-indices[m],H)
        assert r==0
        A.append(v)
    return A


# Fixed precision intervals. I(lo,hi) denotes [lo/S,hi/S].
S=1<<1250


def asI(x):
    return x if isinstance(x,I) else I(x*S,x*S)


class I:
    def __init__(self,a,b):
        assert type(a)==type(b)==int and a<=b
        self.a,self.b=a,b

    def __neg__(self):
        return I(-self.b,-self.a)

    def __add__(self,v):
        v=asI(v)
        return I(self.a+v.a,self.b+v.b)

    __radd__=__add__

    def __sub__(self,v):
        return self+(-v)

    def __rsub__(self,v):
        return v+(-self)

    def __mul__(self,v):
        v=asI(v)
        pts=(self.a*v.a,self.a*v.b,self.b*v.a,self.b*v.b)
        return I(min(pts)//S,-(-max(pts)//S))

    __rmul__=__mul__

    def __truediv__(self,v):
        return self*asI(v).inverse()

    def __rtruediv__(self,v):
        return self.inverse()*v

    def inverse(self):
        assert self.a>0
        return I((S*S)//self.b,-(-(S*S)//self.a))

    def sqrt(self):
        assert self.a>=0
        return I(isqrt(S*self.a),1+isqrt(S*self.b))

    def __pow__(self,j):
        assert j>=0
        a,x=asI(1),self
        while j:
            if j%2:
                a=a*x
            x=x*x
            j//=2
        return a


def point(x):
    # Solve 16u(1-u)^2 = x(1-xu), u=y(t). Bracket each exact endpoint.
    assert 0<x.a<=x.b<S
    def at(y):
        i,j=0,S//8
        while j-i>1:
            v=(i+j)//2
            if 16*v*(S-v)**2<y*(S*S-y*v):
                i=v
            else:
                j=v
        return i,j
    u=I(at(x.a)[0],at(x.b)[1])
    t=u*(1-u)
    assert 0<t.a<=t.b<S//16
    slope=(16*(1-u)*(1-3*u)+x*x)/((1-u*2)*(1-2*x*u))
    return t,slope


def landen(r):
    x=asI(1)/2
    prod,der,dx=asI(1),asI(0),asI(1)
    for _ in range(r):
        s=(1-x).sqrt()
        mult=2/(1+s)
        der=der*mult+prod*dx/(s*(1+s)**2)
        prod=prod*mult
        dx=2*(1-s)*dx/(s*(1+s)**3)
        x=((1-s)/(1+s))**2
    t,slope=point(x)
    return t,prod*der/2,prod**2*dx/(4*slope)


def series_square(P):
    v=[1]+[4*i for i in P]
    d=[sum(u*v[j-i] for i,u in enumerate(v[:j+1])) for j in range(len(v))]
    for m in range(1,len(d)):
        assert 0<d[m]<=16**(m-1)*(m+7) and d[m]%8==0
        assert (d[m]//8)%2==(m==1 or m.bit_count()==2)
    return d


def interval(d,r):
    t,a,b=landen(r)
    n=len(d)-1
    z=16*t
    D,E=asI(d[n]),asI(0)
    for j in reversed(range(n)):
        E=D+t*E
        D=d[j]+t*D
    err1=(n+8)*z**(n+1)/(16*(1-z)**2)
    err2=2*(n+1)*(n+8)*z**n/(1-z)**3
    invpi=a*(D+I(0,err1.b))+b*(E+I(0,err2.b))
    return 1/invpi

def machin():
    def arctan_inv(x):
        # Alternating with explicit tail, rational endpoints.
        s=asI(0)
        for j in range(320):
            s+=(-1)**j * (asI(1)/((2*j+1)*x**(2*j+1)))
        u=(asI(1)/(641*x**641)).b
        return s+I(0,u)
    return 16*arctan_inv(5)-4*arctan_inv(239)


def common(lo,hi):
    for j in reversed(range(320)):
        if lo*10**j//S==hi*10**j//S:
            return j,str(lo*10**j//S)
    return -1,""


def run():
    ref=machin()
    refdig,_=common(ref.a,ref.b)
    assert refdig>=310
    L=recurrence(3,5,11)
    A=reconstruct({j:L[j-1] for j in [3]+list(range(5,len(L)+1))})
    assert A==catalan(9)
    print("Recovered integer coefficients from depths 3,5..11:",*A)
    d=series_square(plain_period(A))
    print("Square coefficients:",*d)
    for n in [10,30,60,120]:
        if n>10:
            d=series_square(plain_period(catalan(n-1)))
        print("n =",n)
        for r in range(5):
            e=interval(d,r)
            assert e.a<=ref.b and e.b>=ref.a
            digits,raw=common(e.a,e.b)
            print("   r =",r,"certified decimals =",(">=319" if digits==319 else digits) if digits>=0 else "no common units digit")
            if n==10 and r==4:
                assert digits>=220
                print("   "+raw[0]+"."+raw[1:])
    print("Integer endpoints, compared with Machin intervals.")


if __name__=="__main__":
    run()
