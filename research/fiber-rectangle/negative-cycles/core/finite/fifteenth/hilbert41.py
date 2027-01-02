"""Certified H_{-32231}(X+1728) modulo 41, using only integer balls."""
import sys
from pathlib import Path
from math import isqrt
here=Path(__file__).resolve().parent
src=here.parent/'fourteenth'
if not src.is_dir():
    src=here.parent/'finite'/'fourteenth'
sys.path.insert(0,str(src))
from fields41 import D,reduced_forms

bits=14592
S=1<<bits
def up(a,b):
    return -((-a)//b)

# z=(x+iy)/S with absolute coordinate-error sum <= r/S.
class Ball:
    __slots__=('x','y','r')
    def __init__(self,x,y=0,r=0):
        self.x=x;self.y=y;self.r=r
    def __add__(z,w):
        return Ball(z.x+w.x,z.y+w.y,z.r+w.r)
    def __neg__(z):
        return Ball(-z.x,-z.y,z.r)
    def __sub__(z,w):
        return z+(-w)
    def __mul__(z,w):
        x,y,r=z.x,z.y,z.r
        a,b,s=w.x,w.y,w.r
        return Ball((x*a-y*b)>>bits,(x*b+y*a)>>bits,2+up((abs(x)+abs(y)+r)*s+(abs(a)+abs(b))*r,S))
    def by(z,n):
        return Ball(z.x*n,z.y*n,z.r*abs(n))
    def div(z,n):
        assert n>0
        return Ball(z.x//n,z.y//n,2+up(z.r,n))
    def inv(z):
        x,y,r=z.x,z.y,z.r
        m=max(abs(x),abs(y))
        assert m>r
        d=x*x+y*y
        return Ball((x<<(2*bits))//d,((-y)<<(2*bits))//d,2+up(r<<(2*bits+2),m*(m-r)))
    def wide(z,t):
        return Ball(z.x,z.y,z.r+t)
    def abs1(z):
        return abs(z.x)+abs(z.y)+z.r

def atom(n):
    return Ball(n*S)
one=atom(1)
zero=atom(0)

def atan_inv(u):
    # Alternating arctan(1/u). The first omitted term is below one ulp.
    x=0;t=S//u;n=0
    while t:
        x+=(-1)**n*(t//(2*n+1))
        t//=u*u;n+=1
    return Ball(x,0,n+1)
pi=atan_inv(5).by(16)-atan_inv(239).by(4)
root=Ball(isqrt((-D)<<(2*bits)),0,1)

def exp(z):
    assert z.abs1()<512*S
    t=z.div(1<<137)
    assert t.abs1()<S>>127
    # Horner to order 119. The tail is < 2*(2^-127)^120 < 1/S.
    v=one
    for n in range(119,0,-1):
        v=one+(v*t).div(n)
    v=v.wide(1)
    for _ in range(137):v=v*v
    return v

def jvalue(a,b):
    z=exp(-(pi*Ball(root.x,b*S,root.r)).div(2*a))
    assert z.abs1()<S//8
    # theta_3 and theta_2/(2 z^(1/4)), ending at n=71.
    u=one;v=one;s=z;t=z*z;A=s;B=t
    for n in range(1,72):
        u=u+s.by(2);v=v+t
        if n<71:
            A=A*z*z;B=B*z*z
            s=s*A;t=t*B
    # both omitted tails are < 4*(1/8)^(72^2) < 1/S.
    ratio=v.wide(1)*u.wide(1).inv()
    y=ratio*ratio
    lam=z.by(16)*y*y
    d=lam*(one-lam)
    e=one-d
    return (e*e*e).by(256)*(d*d).inv()

def polynomial(verbose=False):
    poly=[one]
    for a,b,c in reduced_forms(D):
        if b<0:continue
        x=jvalue(a,b)-atom(1728)
        if b==0 or a==b or a==c:
            assert abs(x.y)<=x.r
            factor=[Ball(-x.x,0,x.r),one]
        else:
            factor=[Ball((x.x*x.x+x.y*x.y)>>bits,0,1+up(x.r*(2*max(abs(x.x),abs(x.y))+x.r),S)),Ball(-2*x.x,0,2*x.r),one]
        prod=[zero]*(len(poly)+len(factor)-1)
        for i,v in enumerate(poly):
            for k,w in enumerate(factor):
                prod[i+k]=prod[i+k]+v*w
        poly=prod
    assert len(poly)==243 and all(v.r<S//2 and not v.y for v in poly)
    H=[]
    for v in poly:
        x=(v.x+S//2)>>bits
        assert abs(v.x-x*S)<=v.r
        H.append(x)
    assert H[-1]==1
    R=isqrt(H[0])
    assert R*R==H[0] and R%41==25 and H[0]%1681==1486
    if not verbose:return H
    print('degree, max coefficient bits, ball radii less than 2^k',len(H)-1,max(abs(v).bit_length() for v in H),max(v.r.bit_length() for v in poly)-bits)
    print('shifted H_D mod 41, constant first')
    print(*(v%41 for v in H))
    return H

if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    polynomial(True)
