"""Certificate of the elementary inequalities in tail.md. Python >=3.10."""
from fractions import Fraction as Q
from math import factorial
from functools import cache
if not __debug__:
    raise RuntimeError("Enable assertions")

def atan(x,n):
    return sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(n))
p=Q(314159265358979,10**14)
P=p+Q(1,10**14)
a,b=Q(1,5),Q(1,239)
assert p<16*atan(a,14)-4*atan(b,5)
assert P>16*atan(a,15)-4*atan(b,4)
# All applications of exp_hi have argument <= 2. The omitted tail
# is at most twice the first omitted term.
@cache
def exp_hi(x):
    assert 0<=x<=2
    return sum(x**i/factorial(i) for i in range(23))+2*x**23/factorial(23)
def exp_lo(x,n=140):
    assert x>=0
    return sum(x**i/factorial(i) for i in range(n))
def poly(z,sign,offset,n):
    # First n terms of sum (sign*z)^i/(2i+offset)!.
    return sum((sign*z)**i/factorial(2*i+offset) for i in range(n))
@cache
def M_hi(x):
    assert 0<=x<1
    s=poly((P*x)**2,-1,1,12)
    assert s>0
    return 1/s
@cache
def M_lo(x):
    return 1/poly((p*x)**2,-1,1,13)
def inv2(r,t):
    # Upper bound on |sin(pi*z)/(pi*z)|^2 at Re z=t on |z|=r.
    a=(2*P)**2*(r*r-t*t)
    b=(2*P*t)**2
    assert 0<=a<36 and 0<=b<36
    ch=poly(a,1,0,20)+2*a**20/factorial(40)
    # Lower bound for cos(2*pi*t) by alternating truncation at 2*P*t,
    # with a Lipschitz correction covering the change in pi.
    co=poly(b,-1,0,20)-2*(P-p)*t
    return (ch-co)/(2*(p*r)**2)

N=32768
def circle(r,c,d,b,steps,moments):
    for j in range(steps):
        l,u=j*r/steps,(j+1)*r/steps
        inv=inv2(r,l)
        assert inv>0
        def err(k,m):
            return exp_hi(m)*(M_hi(u+k)+2*k/((1+l)**2-k*k))-M_lo(u)
        assert inv*err(b,c+d)**2<Q(9,10)**2
        if moments:
            assert inv*(N*err(Q(1,N),Q(1,N-1)+Q(2,N-2)))**2<26**2
            assert inv*M_hi(u)*N*err(Q(4,N),Q(2,N-1)+Q(8,N-4))<250
    print("radius",r,"intervals",steps,"uniform relative error < 9/10")
    if moments:print("N times absolute mean < 26, N times second moment < 250")

circle(Q(9,10),Q(1,10),Q(17,200),Q(2,125),900,True)
circle(Q(1,4),Q(9,50),Q(1,4),Q(2,25),300,False)
# Concentration: a factor 4 for the Brownian maximum, 2N for the order sums.
for c,d,b,w in [(Q(1,10),Q(17,200),Q(2,125),Q(13,10000)),
                (Q(9,50),Q(1,4),Q(2,25),Q(12,1000))]:
    x=d-Q(4,N)
    v=x*x/(2*(2+Q(4,N)+2*x))
    assert (v-w)*N>1 and exp_lo((v-w)*N)>4*N
    assert exp_lo((b*c-w)*N)>8
    print("bad probability <= exp(-N times",str(w)+")")
# Symmetric tilt bounds.
K=Q(22,5)
assert P*P/3+(1+Q(1,N))/(1-Q(12*16,N))<K
v=exp_hi(36*K/128)-1
assert 6*128*v/6**4<Q(3,2)
assert 1+v/4<2**4
assert exp_lo(Q(9,10)*Q(256,100))>10
assert Q(156,100)/Q(9,10)<Q(174,100)
assert exp_lo(Q(24,10))>10
assert exp_lo(Q(13,10000)*N)>250*N
# Uniform constants in the normalized error.
h=16
assert Q(1,1-4*Q(h*(h+1),N))<Q(104,100)
assert Q(3,2)*h*250<78**2
assert 26+1+Q(174,100)*250+Q(256,100)*78<662
assert Q(104,100)*662*h/Q(N)*Q(10,9)**h<Q(182,100)
assert Q(104,100)*Q(24,10)*2*h*4**h/exp_lo(Q(39,40000)*N)<Q(5,1000)
assert 20*h*N**h/exp_lo(Q(6,1000)*N,360)<Q(1,10**8)
assert Q(182,100)+Q(5,1000)+Q(1,10**8)<Q(15,8)
print("total normalized error times h < 15/8")
