"""Finite Laurent polynomials in w=1-t, theta=t*d/dt.
All digit solves use adjugates over F_5[w^5]. Requires python-flint.
"""
from flint import nmod_poly
p=5
def ring(e):
    global M,F,T,U,t
    M=p**e
    F=lambda s:nmod_poly(s,M)
    T=F([0,1])
    U=1-T
    t=R(U)
class R:
    def __init__(self,u,ord=0):
        self.u=u if isinstance(u,nmod_poly) else F([u%M])
        self.b=ord
        if not self.u:
            self.b=0
            return
        if not self.u[0]:
            i=1
            while not self.u[i]:i+=1
            self.u=self.u.right_shift(i)
            self.b+=i
    def __add__(self,v):
        if not isinstance(v,R):v=R(v)
        d=min(self.b,v.b)
        return R(self.u.left_shift(self.b-d)+v.u.left_shift(v.b-d),d)
    def __neg__(self):return R(-self.u,self.b)
    def __sub__(self,v):return self+(-v)
    def __rsub__(self,v):return (-self)+v
    __radd__=__add__
    def __mul__(self,v):
        if not isinstance(v,R):return R(self.u*(v%M),self.b)
        return R(self.u*v.u,self.b+v.b)
    __rmul__=__mul__
    def __pow__(self,e):return R(self.u**e,self.b*e)
    def d(self):return R((T-1)*(T*self.u.derivative()+self.u*(self.b%M)),self.b-1)
    def bounds(self):return (-self.b,self.u.degree()+self.b)
    def digit(self,i):
        assert all(int(v)%p**i==0 for v in self.u.coeffs())
        return R(F([int(a)//p**i%p for a in self.u.coeffs()]),self.b)
import functools
@functools.lru_cache(None)
def stencil(mod,I):
    a=R(1,1)
    if I==1:L=2*a-1+t,3*t,2*t
    else:
        A1=t*a
        B1=t*(3*a-t)
        L=B1.d()+B1+(t+3),A1.d()+A1+B1,A1
    def run(z):return L[0]*z+L[1]*z.d()+L[2]*z.d().d()
    H=lambda v:nmod_poly(v,5)
    x=H([0,1])
    def decomp(r):
        assert r.b>=0
        v=list(map(int,r.u.left_shift(r.b).coeffs()))
        return [H(v[k::5]) for k in range(5)]
    A=[decomp(run(R(1,j))) for j in range(5)]
    def det(rows,cols):
        if not rows:return H([1])
        return sum((-1)**k*A[rows[0]][j]*det(rows[1:],cols[:k]+cols[k+1:])for k,j in enumerate(cols))
    d=list(range(5))
    D=det(d,d)
    C=[[(-1)**(i+j)*det(d[:j]+d[j+1:],d[:i]+d[i+1:]) for j in d]for i in d]
    assert D == (x if I==1 else 3*x)
    return D,C
def invert(i,RHS):
    D,C=stencil(M,i)
    q,b=divmod(RHS.b,5)
    V=list(map(int,RHS.u.left_shift(b).coeffs()))
    Y=[nmod_poly(V[k::5],5) for k in range(5)]
    N=[sum(Y[j]*C[j][k]for j in range(5))for k in range(5)]
    a=0
    while not D[a]:a+=1
    D=D.right_shift(a)
    Z=[divmod(v,D) for v in N]
    assert all(not r for z,r in Z)
    L=[0]*(max(len(z) for z,r in Z)*5)
    for j,(z,r) in enumerate(Z):
        L[j:j+5*len(z):5]=list(map(int,z.coeffs()))
    return R(F(L),5*(q-a))
def trajectory(e):
    a=R(1,1)
    for i in range(1,e):
        r=a-a*a-t*(a+3*a.d()+2*a.d().d())
        a+=p**i*invert(1,r.digit(i))
    assert not (a-a*a-t*(a+3*a.d()+2*a.d().d())).u
    return a

def cutT(z):
    y,s=divmod(z.u,U)
    assert not s
    return R(y,z.b)
def vec(tau):
    w=R(1,1)
    if tau==0:
        x=3*w**10
        y=t**8+3*t**6+t**5+t**4+2*t**3+2*t**2+3*t
        r=3*t**9+t**8+3*t**7+t**6+2*t**5+3*t**4+t**2+4*t+4
        l=[R(2,-10),R(0),R(0)]
    if tau==-1:
        x=w**2;y=R(1);r=t+3
        l=[R(0),R(1),R(0)]
    if tau==-2:
        x=t**5+4*t**4+4*t+1
        y=t**3+t**2+3*t+2
        r=2*t**4+t**3+t**2+t+3
        l=[2*R(1,-6)*(1+w),R(0),R(4,-4)]
    return [x,y,r],l
def op(h,a,ai,m,u):
    x,y,z=h
    half=pow(2,-1,M)
    return [t*(x.d()+u*x+2*m*a*z),t*(y.d()+u*y)-half*ai*x+z,t*(z.d()+u*z-half*a*y)]
def dot(l,h):return sum(x*y for x,y in zip(l,h))
def Q(u,n=1):
    a,b=divmod(u.u,U**n)
    if b:
        assert all(int(x)%5==0 for x in b.coeffs())
        return R(a,u.b).digit(0)
    return R(a,u.b)
def reduced(h):
    return [x.digit(0) for x in h]
def solve(tau,h):
    v,l=vec(tau)
    assert not (dot(l,v)-1).digit(0).u
    w=R(1,1)
    def act(f,j):
        return reduced(op(f,w,R(1,-1),tau,R(-tau-j)))
    assert all(not x.u for x in act(v,0)),[(x.u,x.b) for x in act(v,0)]
    first=act(h,1)
    z=first
    for j in range(2,6):z=act(z,j)
    z=reduced([x-t**4*y for x,y in zip(z,first)])
    r=z
    for j in range(6,10):r=act(r,j)
    den=R(3,0 if tau==-1 else -5)
    g=reduced([(x-t**4*y)*den for x,y in zip(r,z)])
    L=dot(l,g)
    g=[Q((x-y*L).digit(0),5) for x,y in zip(g,v)]
    val=Q(dot(l,[x-y for x,y in zip(h,act(g,0))]).digit(0))
    chk=reduced([x-y-t*val*a for x,y,a in zip(h,act(g,0),v)])
    assert all(not x.u for x in chk)
    return g,val
def residue(U0,m):
    y=Q(U0+m)
    return (-int(y.u[-y.b-1])%M if y.b<0 else 0),y
def lift(tau,r,e,a):
    q,l=vec(tau)
    anchor=dot(l,q)
    inv=R(1,-1)
    for j in range(e-1):inv+=R(1,-1)*(1-inv*a)
    m=tau+5*r
    u=R(-tau)
    hist=[]
    for i in range(1,e):
        h=[(-x).digit(i) for x in op(q,a,inv,m,u)]
        v,b=solve(tau,h)
        # Fix ell q exactly, including carries in the old lift.
        c=(anchor-dot(l,q)).digit(i)
        b=(b-c.d()).digit(0)
        v=reduced([z+c*y for z,y in zip(v,vec(tau)[0])])
        hist.append(([j.bounds() for j in v],b.bounds()))
        q=[x+5**i*y for x,y in zip(q,v)]
        u+=5**i*b
        assert (int(u.u(1))+m)%5**(i+1)==0
    assert all(not j.u for j in op(q,a,inv,m,u))
    assert not (dot(l,q)-anchor).u
    d,y=residue(u,m)
    bad=[]
    for i,V in enumerate(y.u.coeffs()):
        if not V:continue
        k=y.b+i+1
        if k==0: continue
        b=0
        h=k
        while not h%5:b+=1;h//=5
        if int(V)%5**(b+1): bad.append((k,int(V),b))
    if tau!=-1:
        s=(m+1-(10 if tau==0 else 5)-d)%M
        assert not (s**3-4*s+3*(m+1))%M,(m,d,s)
    return q,u,d,bad,hist

def columns(tau):
    w=R(1,1)
    a=R(2)*(t**5)*(w**5 if tau!=-1 else 1)
    q,l=vec(tau)
    assert not (dot(l,q)-1).digit(0).u
    assert all(not x.u for x in reduced(op(q,w,R(1,-1),tau,R(-tau))))
    def apply(u):
        h=u
        for j in range(5):
            h=reduced(op(h,w,R(1,-1),tau,R(-tau-j)))
        v=reduced(op(u,w,R(1,-1),tau,R(-tau)))
        return reduced([x-t**4*y for x,y in zip(h,v)])
    C=[apply([R(int(i==j)) for j in range(3)]) for i in range(3)]
    assert all(not x.u for x in apply(q))
    assert not sum(C[j][j] for j in range(3)).digit(0).u
    assert not (sum(apply(C[j])[j] for j in range(3))-2*a).digit(0).u
    print('tau',tau,'degree bounds',*[x.bounds()[1] for x in q],
          'C^3=A*C, A=2*t^5*w^%d'%(0 if tau==-1 else 5))
    for row in C:
        assert all(not x.u for x in reduced([y-a*z for y,z in zip(apply(apply(row)),row)]))

def main():
    ring(4)
    a=trajectory(4)
    print('linear determinants in w^5:',stencil(M,1)[0],',',stencil(M,2)[0])
    for tau in (0,-1,-2):
        columns(tau)
        for i in range(4):
            q,z,d,bad,hist=lift(tau,i,4,a)
            assert not bad
            print('T',i,'D mod 625',d,'primitive test OK','alpha bounds',z.bounds())
if __name__=='__main__':
    main()
