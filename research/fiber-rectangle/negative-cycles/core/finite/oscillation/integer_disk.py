"""A separate pure-integer check of accessibility and simplicity of a complex zero.
No complex floating point, no python-flint. Starting intervals from orbit.txt.
Run python3 -B integer_disk.py with assertions enabled.
"""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt
if not __debug__:
    raise RuntimeError("Enable assertions")
D = 2**280
N = 64
steps = 1536

def ceildiv(x, y):
    return -((-x)//y)

def asdisk(x=0, y=0):
    a, b = int(x*D), int(y*D)
    return (a,b,int(x*D != a)+int(y*D != b))

def real_ball(tag):
    row, = [line for line in Path(__file__).with_name('orbit.txt').read_text().splitlines()
            if line.startswith(tag+' in ')]
    a,b = [F(s)*D for s in row.split()[2:]]
    x = a.numerator//a.denominator
    return (x,0,ceildiv(b.numerator,b.denominator)-x)

def up(z):
    return isqrt(z[0]**2 + z[1]**2)+1+z[2]

def down(z):
    return isqrt(z[0]**2 + z[1]**2)-z[2]

def add(z,w):
    return z[0]+w[0],z[1]+w[1],z[2]+w[2]

def negate(z):
    return -z[0],-z[1],z[2]

def mul(z,w):
    a,b,r=z
    c,d,s=w
    radius=ceildiv((abs(a)+abs(b))*s+(abs(c)+abs(d))*r+r*s,D)+2
    return (a*c-b*d)//D,(a*d+b*c)//D,radius

def div(z,k):
    return z[0]//k,z[1]//k,ceildiv(z[2],k)+2

def total(values):
    a=b=r=0
    for x,y,e in values:
        a+=x
        b+=y
        r+=e
    return a,b,r

# Compare the two contraction bounds with R=1/28 at the exact step center.
def tube(u,y,v):
    A=up(y)+4*D
    B=28*up(u)+D
    assert 28**2*up(v)*D**2+A*(28*D**2+B*A)<4*28**3*D**3
    assert 28*D**2+2*B*A < 28**3*D**2

cx,cy=F(-412676114638,10**11),F(134707087480,10**11)
h=asdisk(cx/steps,cy/steps)
assert 8*28*up(h)<D and 512*down(h)>D
r,v=real_ball('r(0)'),real_ball('v(0)')
for j in range(steps):
    u=asdisk(cx*j/steps,cy*j/steps)
    tube(u,r,v)
    # Coupled Taylor equations for the unscaled derivative and the value.
    y=[r]
    vel=[v]
    prev=(0,0,0)
    for i in range(N):
        sq=total(mul(y[k],y[i-k]) for k in range(i+1))
        rhs=add(y[i],negate(add(mul(u,sq),mul(h,prev))))
        y.append(div(mul(h,vel[i]),i+1))
        vel.append(div(mul(add(h,h),rhs),i+1))
        prev=sq
    r=add(total(y),(0,0,ceildiv(4*D,7*8**N)))
    v=add(total(vel),(0,0,ceildiv(4*512*(N+2)*D,7*8**N)))
tube(asdisk(cx,cy),r,v)
assert up(r)*10**13 < 7*D
assert down(v)*100>16*D
for den in (10**10,5*10**8):
    d=F(1,den)
    assert F(up(r),D)+4*(28*d)**2/(1-28*d) < d*F(down(v),D)
print('1536 steps, degree 64, integer disks at scale 2^280')
print('rho(c) real center, imaginary center, radius in grid units:', *r)
print("rho'(c) real center, imaginary center, radius in grid units:", *v)
print('Rouche at 1e-10 and 2e-9: exactly one simple zero in each disk.')
