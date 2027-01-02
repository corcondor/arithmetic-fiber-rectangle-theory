"""5-adic leading slope, ray constant, and an elementary continued-fraction test."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"ternary"))
import ternary as core
from ternary import R,trajectory,cutT,invert
here=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError("enable assertions")
def evaluate(e):
    core.ring(e)
    t,M=core.t,core.M
    a=trajectory(e)
    V=1-a
    ai,vi=R(1,-1),R(1)
    for i in range(e.bit_length()):
        ai*=2-ai*a
        vi*=2-vi*cutT(V)
    assert not (ai*a-1).u and not (vi*cutT(V)-1).u
    beta=a.d()*ai
    Y=(a+2*a.d())*vi*pow(2,-1,M)
    Z=-cutT(a.d())*vi
    u=r=R(0)
    for j in range(e):
        F=(-Y-t*(u.d()+(1+beta+2*Z)*u)-(beta-1)*r).digit(j)
        G=(-r.d()-Z*r-Y*u).digit(j)
        W=R(1,1)*F
        step=invert(2,G+W+W.d())
        corr=(t*(R(1,1)*(step.d()+3*step)-t*step)-W).digit(0)
        u+=5**j*step
        r+=5**j*corr
    assert not (-Y-t*(u.d()+(1+beta+2*Z)*u)-(beta-1)*r).u
    assert not (r.d()+Z*r+Y*u).u
    h=cutT(u+1)
    c=(-int(h.u[-1-h.b]))%M
    assert c%25==5
    B=V*V*u*pow(2,-1,M)
    assert int(B.u(1))==0
    neg=sum(map(int,B.u.coeffs()[:max(0,-B.b)]))%M
    assert neg%25==0
    lam=(-neg//5*pow(c//5,-1,M//5))%(M//5)
    return c,lam

def gauss_reduce(A,B):
    # Two-dimensional integer lattice with no floating point.
    def dot(x,y):return x[0]*y[0]+x[1]*y[1]
    while True:
        if dot(A,A)>dot(B,B):A,B=B,A
        if 2*abs(dot(A,B))<=dot(A,A):return A,B
        q=(2*dot(A,B)+dot(A,A))//(2*dot(A,A))
        B=B[0]-q*A[0],B[1]-q*A[1]

c,lam=evaluate(25)
assert lam%25==5
print("slope modulo 5^25",c)
print("Lambda modulo 5^24",lam)
data=(here/"slope500.txt").read_text().split()
assert data[0]=="1"
s=int(data[1])
assert s%5**25==c
mod=5**500
A,B=gauss_reduce((1,s),(0,mod))
assert abs(A[0]*B[1]-B[0]*A[1])==mod
assert all((y-s*x)%mod==0 for x,y in [A,B])
norm=lambda x:x[0]**2+x[1]**2
assert norm(A)<=norm(B) and abs(2*(A[0]*B[0]+A[1]*B[1]))<=norm(A)
print("basis A",*A)
print("basis B",*B)
print("shortest squared norm",norm(A))
assert norm(A)>2*10**346 and 10**173*5**500<10**1153
print("all a>=0 and 1<=k<=10^173 coprime to 5, k*5^a-1>=1: nonzero")
