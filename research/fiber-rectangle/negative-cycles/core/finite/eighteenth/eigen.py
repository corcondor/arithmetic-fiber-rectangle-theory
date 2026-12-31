"""Verify the full small eigenvalue by direct curvature multiplication.
Run in the finite/ chapter of the same checkout. Python 3.10+.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"thirteenth"))
from curvature import direct, branch
from itertools import permutations
if not __debug__:raise RuntimeError("Enable assertions")

def check(p,r,k):
    N=(2*k+1)*p
    width=((N+1)*(p-1)**2).bit_length()
    mask=(1<<width)-1
    def mul(a,b):
        x=sum(v<<(i*width) for i,v in enumerate(a))
        y=sum(v<<(i*width) for i,v in enumerate(b))
        z=x*y
        return [((z>>(i*width))&mask)%p for i in range(N+1)]
    def add(*a):
        return [sum(b)%p for b in zip(*a)]
    def times(t,a):
        return [t*v%p for v in a]
    def shift(a):
        return [0]+a[:-1]
    def inv(a):
        assert a[0]==1
        b=[1]
        for i in range(1,N+1):
            b.append(-sum(a[j]*b[i-j] for j in range(1,i+1))%p)
        return b
    def deriv(a):
        return shift([-i*v%p for i,v in enumerate(a)])

    # Compute the full rank-three curvature without using the U equation.
    c=branch(p,N//2)
    a=[c[i//2] if not i%2 else 0 for i in range(N+1)]
    ia=inv(a)
    unit=[1]+[0]*N
    zero=[0]*(N+1)
    T=[]
    for col in range(3):
        x,y,z=[unit if j==col else zero for j in range(3)]
        for _ in range(p):
            x,y,z=(add(deriv(x), times(-1,mul(ia,y))),
                   add(deriv(y),times(-1,shift(y)),times(-1,mul(a,z))),
                   add(deriv(z),times(2,y),times(4*r,shift(mul(a,x)))))
        T.append((x,y,z))
    assert add(*[T[i][i] for i in range(3)])==zero
    q=times(-pow(2,-1,p),add(*[mul(T[i][j],T[j][i]) for i in range(3) for j in range(3)]))
    det=zero
    for i,j,l in permutations(range(3)):
        sign=1 if j==(i+1)%3 else -1
        det=add(det,times(sign,mul(T[0][i],mul(T[1][j],T[2][l]))))
    assert q[0]==2 and all(not v or i%(2*p)==0 for i,v in enumerate(q))
    assert all(not v or i%(2*p)==p for i,v in enumerate(det))

    # tau is the unique small eigenvalue, tau^3+q*tau=det.
    # Work in s^p, then compare all coefficients against independent delta data.
    d=det[::p]; b=q[::p]
    tau=[0]
    for i in range(1,len(d)):
        cube=sum(tau[j]*tau[l]*tau[i-j-l] for j in range(1,i) for l in range(1,i-j))
        tau.append((d[i]-cube-sum(tau[i-j]*b[j] for j in range(1,i)))*pow(2,-1,p)%p)
    rho=shift(a)
    xx=mul(rho,rho)
    h=times(2,mul(ia,deriv(rho)[1:]+[0]))
    delta=direct(p,r,k*p)
    e=zero
    for val in reversed(delta):
        e=mul(xx,add(e,times(val,unit)))
    lam=times(-2*r*r*(r+1),mul(h,e))
    assert tau==lam[:len(tau)],(p,r,delta,tau,lam[:len(tau)])
    return delta,tau[3::2]

if __name__=="__main__":
    tests=0
    for p in (5,7,11,13,17,19,23,29,31):
        for r in range(1,p-1):
            d,t=check(p,r,6)
            if (p,r) in ((5,3),(7,1),(11,6),(13,5),(17,1),(17,2),(19,8)):
                print("p,r",p,r,"discrepancies",*d,"small eigenvalue",*t)
            tests+=1
    print(tests,"rows. All coefficients through s^(13p) match.")
