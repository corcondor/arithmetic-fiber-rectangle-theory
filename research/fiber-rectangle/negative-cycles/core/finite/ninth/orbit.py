"""Integer-only enclosure of the real trajectory and its unique CM crossing.
Run with python3 -B orbit.py. All decimal endpoints are outward bounds.
"""
from fractions import Fraction as F

U, N = 128, 90
D = 2**360                         # integer scale
M, K = 16, 64                      # mesh and degree

def up(a,b):
    assert b>0
    return -((-a)//b)

def ceil(x):
    return up(x.numerator,x.denominator)

def add_abs(t):
    return sum(map(abs,t))

def init():
    c=[1]
    for n in range(1,N+1):
        c.append(-n*(2*n-1)*c[-1]-sum(c[i]*c[n-i] for i in range(1,n)))
    # R_N(u) = sum c_k / u^(2k+1). Bound the entire omitted residual.
    rho=F(0)
    for n in range(N+1,2*N+1):
        coeff=2*sum(c[i]*c[n-i] for i in range(n-N,N+1))
        if n==N+1:
            coeff+=(2*N+1)*(2*N+2)*c[N]
        rho+=F(abs(coeff),U**(2*n+1))
    rem=2*U*rho/(2*N+2)
    assert 0<rho<F(7,10**80) and 8*F(1,U)+rem*U**2/8<F(1,2)
    assert sum(F(abs(c[k]),U**(2*k-4)) for k in range(2,N+1))+rem*U**5<6
    assert sum(F((2*k+1)*abs(c[k]),U**(2*k-2)) for k in range(1,N+1))+rem*U**4<4
    r=sum(F(c[k],U**(2*k+1)) for k in range(N+1))
    v=sum(-F((2*k+1)*c[k],U**(2*k+2)) for k in range(N+1))
    assert ceil(D*rem)+2+M < D//10**78
    print("tail residual < 7e-80, initial norm < 1e-78")
    return int(D*r),M*int(D*v/M),ceil(D*rem)+2+M

def step(i,r,v,E):
    # s=i-Mu from 0 to 1. P(s)=sum a[k]*s^k/D. b is the square at scale D^2.
    assert v%M==0
    a=[r,-v//M]
    b=[0]*(2*K+2)
    residue=0
    for k in range(2*K+2):
        b[k]=sum(a[j]*a[k-j] for j in range(max(0,k-K),min(K,k)+1))
        f=(2*M*D*a[k] if k<=K else 0)-2*i*b[k]+2*b[k-1]
        if k<=K-2:
            factor=M**3*D*(k+1)*(k+2)
            a.append(f//factor)
            f-=a[-1]*factor
        residue+=abs(f)
    # B bounds |1-u P| at scale MD. Residual has scale M D^2.
    q=[M*D-i*a[0]]+[a[j-1]-i*a[j] for j in range(1,K+1)]+[a[K]]
    B=add_abs(q)
    # E/D bounds sqrt(2*error^2+derivative_error^2) at the starting node.
    eps=up(D,10**60)
    den=M*M*D-3*B-i*eps
    T=up(M*M*D*E+residue,den)
    assert 0<=E<=T<eps
    rlo=a[0]-add_abs(a[1:])-T
    spread=M*sum(k*abs(a[k]) for k in range(2,K+1))+T
    vmax=abs(v)+spread
    blo=q[0]-add_abs(q[1:])-i*T
    assert rlo>0 and v+spread<0 and blo>0, i
    assert vmax*vmax*M*D<2*rlo*rlo*blo, i
    return sum(a),-M*sum(k*a[k] for k in range(1,K+1)),T,a

def iv_mul(x,y):
    t=[a*b for a in x for b in y]
    return min(t)//D,up(max(t),D)

def iv_eval(a,s,E):
    y=(0,0)
    for k in reversed(a):
        l,h=iv_mul(y,s)
        y=(l+k,h+k)
    return (y[0]-E,y[1]+E)

def iv_A(i,a,E,u):
    s=(i*D-M*u[1],i*D-M*u[0])
    assert 0<=s[0]<=s[1]<=D
    r=iv_eval(a,s,E)
    v=iv_eval([-M*k*a[k] for k in range(1,K+1)],s,E)
    z=iv_mul(u,r)
    w2=iv_mul(iv_mul(u,v),iv_mul(u,v))
    z2=iv_mul(z,z)
    z3=iv_mul(z,z2)
    val=(D+3*w2[0]-6*z2[1]+4*z3[0],D+3*w2[1]-6*z2[0]+4*z3[1])
    return val,r,v

def digits(name,y,places=56):
    p=10**places
    l=y[0]*p//D
    h=up(y[1]*p,D)
    def dec(k):
        return ('-' if k<0 else '')+str(abs(k)//p)+'.'+str(abs(k)%p).zfill(places)
    assert 0<h-l<=2,(name,h-l)
    print(name,'in',dec(l),dec(h))

def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    r,v,E=init()
    for i in range(M*U,0,-1):
        r,v,E,a=step(i,r,v,E)
        if i==15:
            pick=i,a,E
    print("certified segments",M*U,"positive r, negative v, negative A' for u>0")
    assert E*10**65<D
    print("trajectory error norm on mesh < 1e-65")
    digits("r(0)",(r-E,r+E))
    digits("v(0)",(v-E,v+E))
    i,a,E=pick
    def sign(x):
        l,h=iv_A(i,a,E,(x,x))[0]
        assert h<0 or l>0
        return 1 if l>0 else -1
    l,h=(i-1)*D//M,i*D//M
    assert sign(l)==1 and sign(h)==-1
    for _ in range(198):
        m=(l+h)//2
        if sign(m)>0:l=m
        else:h=m
    assert sign(l)==1 and sign(h)==-1
    _,r,v=iv_A(i,a,E,(l,h))
    digits("u_CM",(l,h))
    digits("r_CM",r)
    digits("x_CM",iv_mul(r,r))
    digits("W_CM",(-v[1],-v[0]))
    digits("u*r at CM",iv_mul((l,h),r))

if __name__=='__main__':
    main()
