"""Certificate of the elementary inequalities in tilt.md. Python >=3.10."""
from fractions import Fraction as Q
from math import factorial, comb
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

# All quantities in this certificate are exact rationals.
N=8192
H=14
def v(x):
    return Q(str(x))
def moment_grid(l,u,inv,mass,eps):
    # Hölder bounds on unperturbed integrals, plus the uniform perturbation.
    M=M_hi(u)
    def B(i,k):
        return factorial(i)*((1-u-k)**(-i-1)+(1+l-k)**(-i-1))
    Z=N*(exp_hi(eps)-1)**2*mass**2
    b2=exp_hi(Q(11,N))*(v("8.01")*M+v("2.01")*B(1,Q(4,N)))
    tot2=v("1.15")*inv*(M*b2+Z/v("0.15"))
    assert tot2<195
    b4=0
    for i,c in [(2,v("3.2")),(3,115),(4,350)]:
        b4+=Q(c,N**(i-2))*sum(comb(i,j)*4**(i-j)*2**j*B(j,Q(17,N)) for j in range(i+1))
    b4*=v("2.02")
    tot4=v("1.08")**3*inv**2*(M**3*b4+Z**2/v("0.08")**3)/N
    assert tot4<27
def circle(r,c,d,b,steps,w,cap,moments):
    x=d-Q(4,N)
    m=x*x/(2*(2+Q(4,N)+2*x))
    assert m*N-w>1 and exp_lo(m*N-w)>4*N
    assert b*c*N>w and exp_lo(b*c*N-w)>8
    eps=(v("1.387")+d)*Q(2*H,N-2*H)
    for j in range(steps):
        l,u=j*r/steps,(j+1)*r/steps
        inv=inv2(r,l)
        assert inv>0
        mass=exp_hi(c+d)*(M_hi(u+b)+2*b/((1+l)**2-b*b))
        assert inv*(exp_hi(eps)*mass-M_lo(u))**2<cap**2
        if moments: moment_grid(l,u,inv,mass,eps)
    print("radius",r,"cells",steps,"relative error <",cap,"complement rate >=",w)
    if moments: print("N times second moment < 195 and N times fourth moment < 27")
assert exp_lo(v("1.387"))>4
for r,c,d,b,steps,w,cap,first in [
 ("0.9","0.094","0.101","0.014",1200,"8.35","0.9",True),
 ("0.84","0.11","0.13","0.025",500,"19","0.95",False),
 ("0.62","0.12","0.188","0.058",500,"49","0.99",False),
 ("0.16","0.18","0.3","0.09",200,"129","0.99",False)]:
    circle(v(r),v(c),v(d),v(b),steps,v(w),v(cap),first)

# Bounds on the second and fourth moments in real space.
G=Q(N,N-8)
assert Q(8*N,N-4)<v("8.01")
assert Q(2*N,N-1)+Q(8*N,N-4)<11
assert 2+Q(4,N)*v("8.01")<v("2.01")
k1,k2=v("4.26"),v("1.003")
assert Q(N,4*(N-1))+4*G<k1 and G**2<k2
assert 16*G**3<17 and 96*G**4<97
assert Q(4*N,N-1)+32*G<37 and 16*G<17
assert 2*exp_hi(Q(37,N))<v("2.02")
assert k1**4<350 and 6*k1*k1*k2<115
assert 3*k2**2+4*k1*Q(17,4*N)+Q(97,16*N)<v("3.2")
# Logarithmic remainder and first moment.
assert exp_lo(v("2.303"))>10 and exp_lo(Q(3))>20 and exp_lo(Q(5))>100
q=v("0.9")
assert Q(1,2)+Q(1,24)<v("0.55")
assert (v("2.303")-q-q*q/2-q**3/3)/q**4+Q(2,3)<v("1.85")
assert v("0.55")*195+v("1.85")*27<160
assert Q(N,N-1)+Q(2*N,N-2)<v("3.1")
eps=(v("1.387")+v("0.101"))*Q(2*H,N-2*H)
assert N*(exp_hi(eps)-1)<v("3.02")*H
assert N < Q(9,4)*exp_lo(v("8.35"))
assert v("3.1")+Q(9,2)+v("3.02")*H<4*H
# Sinc integral. For h>=14 the ratio of successive terms is bounded
# by P^2/h for j>=3, with sharper bounds for j=1,2.
assert 1+P**2/(6*13)*(1+3*P**2/(4*11*5)/(1-P**2/H))<v("1.19")
assert Q(1,1-Q((H+2)*(H+4),N))<v("1.04")
for h in range(2,H+1,2):
    C=v("1.19") if h==H else sum(Q(comb(h//2,j)*factorial(h-2*j),(2*j+1)*factorial(h))*P**(2*j) for j in range(h//2+1))
    assert 2*C*h*(4*H+2*(h+1))*v("1.04")*exp_hi(Q(11,N))/N<v("0.37")
# Control of derivatives outside all good events.
assert Q(H,N)<Q(1,6)
assert 3*(1+3*exp_hi(Q(2)))<70
assert 1+Q(64*H,N//2-16*H)<v("1.05")**8
assert Q(2*N,N-18*H)<v("2.07")
assert 70*v("1.05")*exp_hi(Q(207,200))**2<590
assert 2*Q(2,2)/(1-Q(H,N))**H<3
# Six pieces in the final normalized bound on the error.
assert Q(160*H,N)/(q-Q(H,N))**H<v("1.24")
for r,w,a,bound in [("0.84","8.35",3,"0.12"),("0.62","19",5,"0.001"),("0.16","49",5,"0.000001")]:
    assert H*a/(v(r)-Q(H,N))**H/exp_lo(v(w))<v(bound)
    assert (1+Q(1,H))/(v(r)-Q(H,N))<exp_lo(v(w))
assert H*600**H/exp_lo(Q(129*7,8),330)<v("0.000001")
assert (1+Q(1,H))*600<exp_lo(Q(129*7,8))
assert (1+Q(1,H))/(2*(q-Q(H,N)))<1
assert sum(v(x) for x in ["0.37","1.24","0.12","0.001","0.000001","0.000001"])<Q(7,4)
print("normalized additive error < 7/4")
