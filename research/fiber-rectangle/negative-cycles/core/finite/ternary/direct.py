"""Compare the 5-adic formula to integer operator products.
No trajectory data or coefficient tables are loaded from disk.
"""
import ternary as s
from math import factorial, comb
from flint import fmpz_poly as Poly

def values(N):
    W=[0,1]
    V=[0,1]
    for k in range(2,N+1):
        W.append(sum(W[k-j]*V[j]*(1-2*j) for j in range(1,k)))
        h=(k+1)*sum(W[k+1-j]*W[j] for j in range(1,k+1))
        assert not h%2
        V.append(h//2)
    w,v=Poly(W),Poly(V)
    x=Poly([0,1])
    def cut(P):
        return P.truncate(N+1)
    assert v==cut(w*w.derivative()) and w==cut(x+w*(v-2*x*v.derivative()))
    K=cut((w**3)//(x**2))
    B=cut(w*(w*v.derivative()).derivative())
    def act(b):
        J=x*b.derivative()
        U=cut(K*(x*J.derivative()))
        return cut(J+2*(x*U).derivative())
    for p,rs in ((5,[1,2]),(11,[1])):
        for r in rs:
            z=x**r
            for i in range(p):
                z=act(z)-i*z
            assert z[r+p]%p
            print('p',p,'r',r,'base',int(B[r])%p if r==1 else 'see L2','step',int(z[r+p])%p)
    vals=[0]
    for m in range(1,N+1):
        vals.append(int(B[m]))
        B=act(B)-m*B
        assert not B[m]
    assert [u*4**j for j,u in enumerate(vals[1:5])]==[1,-36,1728,144000]
    return vals

def evaluate(q,u,d,m,a,e):
    # Primitive and exponential at precision e. For this check the
    # division losses are bounded again from the support and factorial.
    R,M=s.R,s.M
    y=s.Q(u+m)
    B={}
    for i,v in enumerate(y.u.coeffs()):
        if not v:continue
        l=y.b+i+1
        if not l:continue
        k=int(v);j=l
        while j%5==0:
            assert not k%5
            j//=5;k//=5
        B[l]=-k*pow(j,-1,M)%M
    B[0]=(-sum(B.values()))%M
    assert all(x%5==0 for x in B.values())
    assert max(map(abs,B)) < 5**(e-3)
    H=sum((R(v,i) for i,v in B.items()),R(0))
    # 5^4/4! and all subsequent terms vanish modulo 125.
    b=1+H+(H**2)*pow(2,-1,M)+(H**3)*pow(6,-1,M)
    inv=R(1,-1)
    for i in range(e-1):inv+=R(1,-1)*(1-inv*a)
    P=-(a.d()*inv).d()*q[2]*pow(int(q[2].u(1)),-1,M)*b
    def choose(n):
        return comb(n,m) if n>=0 else (-1)**m*comb(m-n-1,m)
    return sum((-1)**m*int(x)*choose(j+P.b+d)
               for j,x in enumerate(P.u.coeffs()) if int(x)%125)%125

def check(N=110,e=8):
    vals=values(max(N,625))
    s.ring(e)
    a=s.trajectory(e)
    for tau in (0,-1,-2):
        answers=[]
        for m in range(1,N+1):
            if (m-tau)%5: continue
            q,u,d,bad,hist=s.lift(tau,(m-tau)//5,e,a)
            assert not bad
            x=evaluate(q,u,d,m,a,e)
            f=factorial(m-1)
            h=1
            while not f%5:
                f//=5;h*=5
            assert vals[m]%h==0 and (vals[m]//h-f*x)%125==0
            answers.append(x)
        print('tau',tau,'S mod 125:',*answers)
    print('all three discs checked through',N)
    z=0
    for m in range(4,626,5):
        u=(m+1)//5
        v,j=divmod(u,5)
        f=(m+1)*factorial(m-1)
        h=1
        while f%5==0:
            f//=5;h*=5
        d=s.lift(-1,u,e,a)[2]
        assert v-int(j==0)<25 and e>=4
        assert d%25==0
        l=d//25
        def A(i,k):
            if i<0:return 0
            if k<0:return comb(i-k-1,i)
            return (-1)**i*comb(k,i)
        y=[-A(v-1,l-1),-2*A(v,l),A(v,l-1),2*A(v,l-1),3*A(v,l-1)][j]
        assert vals[m]%(25*h)==0 and (vals[m]//(25*h)-f*y)%5==0
        z+=int(y%5!=0)
    print('shifted double division through 624, units at the first possible digit',z)
    for tau in (0,-2):
        for r in range(1,4):
            count=0
            for u in range(1,5**r+1):
                m=5*u+tau
                v=vals[m]
                f=factorial(m-1)
                while not f%5:
                    f//=5
                    assert not v%5
                    v//=5
                count+=int(v%5!=0)
            assert count==3**r
            print('tau',tau,'r',r,'units',count)
if __name__=='__main__':
    check()
