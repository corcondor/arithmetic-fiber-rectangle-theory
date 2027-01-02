"""Residue on the shifted branch, by an exact computation over F5(v).
All w-polynomials are finite Laurent polynomials. No parameter samples.
"""
from flint import nmod_poly
def run():
    p=5
    def P(v):return nmod_poly([v%5],5) if isinstance(v,int) else v
    def H(v):return nmod_poly([v%25],25) if isinstance(v,int) else v
    class L:
        def __init__(self,v,h=0,k=5):
            self.k=k
            if isinstance(v,dict):
                self.d={j:a for j,a in v.items() if a}
            else:
                self.d={h:(P if k==5 else H)(v)} if v else {}
        def __add__(self,v):
            if not isinstance(v,L):v=L(v,k=self.k)
            assert v.k==self.k
            z=self.d.copy()
            for j,a in v.d.items():z[j]=z.get(j,0)+a
            return L(z,k=self.k)
        __radd__=__add__
        def __neg__(self):return L({j:-a for j,a in self.d.items()},k=self.k)
        def __sub__(self,v):return self+(-v)
        def __rsub__(self,v):return (-self)+v
        def __mul__(self,v):
            if not isinstance(v,L):v=L(v,k=self.k)
            assert self.k==v.k
            z={}
            for j,a in self.d.items():
                for i,b in v.d.items():
                    z[i+j]=z.get(i+j,0)+a*b
            return L(z,k=self.k)
        __rmul__=__mul__
        def __pow__(self,n):
            assert n>=0
            return self*self**(n-1) if n else L(1,k=self.k)
        def dth(self):return L({j-1:a*(j%self.k) for j,a in self.d.items()},k=self.k)*L({0:(P if self.k==5 else H)(-1),1:(P if self.k==5 else H)(1)},k=self.k)
        def lift(self):return L({j:nmod_poly(list(map(int,a.coeffs())),25)for j,a in self.d.items()},k=25)
        def get(self,i):return self.d.get(i,(P if self.k==5 else H)(0))
        def restrict(self,l,r):return L({j:a for j,a in self.d.items() if l<=j<=r},k=self.k)
        def red(self,d=1):
            z={}
            for j,a in self.d.items():
                assert all(int(c)%d==0 for c in a.coeffs())
                z[j]=nmod_poly([int(c)//d%5 for c in a.coeffs()],5)
            return L(z)
        def order(self):return min(self.d,default=9999)
    def mul(A,B):
        return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
    def tr(A):return sum(A[j][j] for j in range(3))
    def kernel(v,n,d):
        w=L(1,1)
        t=1-w
        z=L(0)
        T=t**5
        # n/d is the integer variable m+1. The matrix C is scaled by d^5.
        B=[[z,z,-2*(n-d)*w*t],[L(3,-1)*d,z,-d],[z,3*w*t*d,z]]
        C=[[L(int(i==j)) for j in range(3)]for i in range(3)]
        for j in range(5):
            M=mul(B,C)
            C=[[d*t*(y.dth()-j*y)-b for y,b in zip(row,r)]for row,r in zip(C,M)]
        C=[[y+t**4*d**4*b for y,b in zip(row,r)]for row,r in zip(C,B)]
        C2=mul(C,C)
        A=T*(2*d**10+3*n**2*d**8*T)
        E=2*(n*d**14-n**5*d**10)*T**2+(3*n**3*d**12+2*n**5*d**10)*T**3
        assert not tr(C).d and not (tr(C2)-2*A).d
        assert not (tr(mul(C2,C))-3*E).d
        return C,C2,A,E
    # First check the characteristic equation on an indeterminate.
    v=L(nmod_poly([0,1],5))
    kernel(v,v,L(1))
    w=L(1,1)
    t=1-w
    d=4-3*v**2
    n=v*(v**2-2)
    C,C2,A,E=kernel(v,n,d)
    r0=d**4*(n+d*v)
    a0,a1,a2=(L(A.get(j)) for j in (0,5,10))
    e0,e1,e2=(L(E.get(j)) for j in (0,5,10))
    assert not (r0**3-a0*r0-e0).d
    g=3*r0**2-a0
    assert g.get(0)(0)
    b=a1*r0+e1
    c=a1*b*g+(a2*r0+e2)*g**2-3*r0*b**2
    z=r0*g**3+b*g**2*w**5+c*w**10
    assert (z**3-A*g**6*z-E*g**9).order()>=15
    h=3*z**2-A*g**6
    J=[[C2[i][j]*g**6+C[i][j]*z*g**3+(z**2-A*g**6)*int(i==j)
        for j in range(3)]for i in range(3)]
    q=[(w**5*row[0]).restrict(-100,11)for row in J]
    ell=[x.restrict(-100,4)for x in J[2]]
    assert min(x.order() for x in q)>=0 and q[2].get(0)(0)
    assert min(x.order() for x in ell)>=-5
    assert q[0].order()>=2
    print('column',*[x.order()for x in q],'row',*[x.order()for x in ell])
    l=[x.lift() for x in ell]
    y=[x.lift() for x in q]
    W=w.lift()
    T=1-W
    D=d.lift()
    N=n.lift()
    a1=3*L(1,-5)+4*L(1,-4)+L(1,-2)+3*L(1,-1)+3+w
    a=W+5*a1.lift()
    inv=L(1,-1).lift()-5*(L(1,-2)*a1).lift()
    assert not (a*inv-1).d
    assert not (a-a**2-T*(a+3*a.dth()+2*a.dth().dth())).d
    # b = 2dt(Bq-theta q), computed modulo 25
    M=[-4*(N-D)*a*T*y[2],D*(inv*y[0]-2*y[2]),D*a*T*y[1]]
    b=[x-2*D*T*j.dth() for x,j in zip(M,y)]
    e=[(y[2]*x-r*b[2]).restrict(-30,4) for r,x in zip(y,b)]
    assert min(x.order() for x in e)>=-5
    E=[x.red(5) for x in e]
    top=-sum(x*y for x,y in zip(E,ell))-a1*q[1]*d*t*q[2]*h
    bot=(2*d*t**2*q[2]**2*h).restrict(0,9)
    assert bot.get(0)(0)
    # Coefficient of w^-1 in top/bot by finite geometric inversion.
    K=L(bot.get(0))
    power=L(1)
    out=L(0)
    for j in range(10):
        out=K*out+L((top*power).get(-1))
        power=(power*(K-bot)).restrict(0,9)
    expect=2*(n+2*d)*(n+d*v)-2*d**2*v
    diff=out*d**2*v-K**10*expect
    print('D/5 residue degrees',out.get(0).degree(),(K**10).get(0).degree())
    if diff.d:
        h=(K**10).get(0)
        u=out.get(0).gcd(h)
        print('computed',out.get(0)//u,'/',h//u)
    assert not diff.d
    print('rational identity and full calculation modulo 25 OK')
if __name__=='__main__':
    run()
