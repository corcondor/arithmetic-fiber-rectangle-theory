"""Directed complex balls for the first zero used in the WKB analysis.
Needs python-flint (tested with 0.9.0). Run without -O.
The initial enclosure is from ninth/orbit.py and ninth/orbit.txt.
"""
from flint import arb, acb, ctx
if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 256
r0 = arb('1.51023150059933132758911114015939449269894843862785972076 +/- 1e-56')
v0 = arb('-1.62231491076670563155701141014785385689700603109196611109 +/- 1e-56')
c = acb(-412676114638,134707087480)/10**11
R = arb(1)/28
N = 72

def local(u, r, v, h):
    # Radius R around u, tube |rho-r| <= 4.
    a = abs(r)+4
    b = abs(u)+R
    assert R*abs(v)+R**2*a*(1+b*a) < 4
    assert R**2*(1+2*b*a) < 1
    assert 8*abs(h) < R
    # Taylor coefficients in z=(t-u)/h.
    y = [r,h*v]
    last = 0
    for j in range(N-1):
        s = sum(y[k]*y[j-k] for k in range(j+1))
        y.append(2*h*h*(y[j]-u*s-h*last)/((j+1)*(j+2)))
        last = s
    # |[z^j]rho| <= 4 / 8^j (j>0).
    e = arb(4)/(7*8**N)
    err = acb(arb(0,e), arb(0,e))
    return y, sum(y)+err, v+(sum(j*y[j] for j in range(2,N+1))+(N+2)*err)/h

def simple_zero():
    h=c/1024
    r,v=acb(r0),acb(v0)
    for i in range(1024):
        _,r,v=local(i*h,r,v,h)
    print("rho(c)",r)
    print("rho'(c)",v)
    d=arb(1)/10**10
    # On |z|=d the Cauchy bound controls all terms of degree >= 2.
    local(c,r,v,h)
    assert abs(r)+4*(d/R)**2/(1-d/R)<abs(v)*d
    assert abs(v-acb('-0.091310017','0.132882434')) < arb('1e-8')
    assert abs(v)>arb('0.16')
    print("Rouche: exactly one simple zero in |u-c| < 1e-10")
    return r,v

if __name__=="__main__":
    simple_zero()

