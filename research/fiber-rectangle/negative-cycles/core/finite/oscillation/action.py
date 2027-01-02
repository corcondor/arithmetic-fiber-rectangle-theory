"""Action at the zero in zero_path.py. Run with assertions enabled.
The branch starts with positive real cube roots at u=0.
"""
from fractions import Fraction as F
from flint import arb, acb
from zero_path import simple_zero, r0, v0, c, local, R, N

def scaled_tail(U=24,n=14):
    # Polynomial P=sum c[k]*t^k, t=u^-2. R_n=P/u.
    a = [1]
    root = [F(1)]
    for j in range(1,n+1):
        a.append(-j*(2*j-1)*a[-1] - sum(a[k]*a[j-k] for k in range(1,j)))
        # 3 P root' = P' root
        root.append(sum(F(4*k-3*j,3*j)*a[k]*root[j-k] for k in range(1,j+1)))
    def conv(p,q):
        d = [0]*(len(p)+len(q)-1)
        for i,x in enumerate(p):
            for j,y in enumerate(q):
                d[i+j] += x*y
        return d
    d=[2*v for v in conv(a,a)]
    for j in range(n+1):
        d[j] -= 2*a[j]
        d[j+1] += (2*j+1)*(2*j+2)*a[j]
    e=conv(conv(root,root),root)
    for j in range(n+1):
        e[j] -= a[j]
    assert not any(d[:n+1]) and not any(e[:n+1])
    norm=lambda x: sum(abs(F(y,U**(2*k))) for k,y in enumerate(x))
    b=2*n+2
    A=norm(a[1:])/U**2
    E=2*norm(d)/b
    assert 3*A*U/(b+1)+U**2*E/(2*b-2)<F(1,2)
    assert A+U*E<F(1,4) and norm(root)-1<F(1,4)
    eps=norm(e)/(b-F(2,3))+U*E/(b-F(5,3))
    t=sum(y/U**(2*k)/(F(2,3)-2*k) for k,y in enumerate(root))
    return arb(4*U**2).root(3)*arb(str(t),arb(str(eps)))

def extend(u,r,v,w,q,h):
    # Y(z)=rho(u+hz), w=(4rho(u))^(1/3) on the chosen sheet
    y,s,t=local(u,r,v,h)
    # Bound g(z)=Y(z)/Y(0)-1 on |z| <= 2.
    major=sum(abs(y[k])*2**k for k in range(1,N+1)) + arb(4)/(3*4**N)
    assert major < abs(r)/2
    # (1+g)^(1/3) by differentiation, constant term 1.
    g=[0]+[a/r for a in y[1:]]
    root=[acb(1)]
    for j in range(1,N+1):
        root.append(sum((4*k-3*j)*g[k]*root[j-k] for k in range(1,j+1))/(3*j))
    eps=arb(0,arb(2)/2**N)
    cut=acb(eps,eps)
    Q=q+h*w*(sum(root[k]/(k+1) for k in range(N+1))+cut)
    W=w*(sum(root)+cut)
    return u+h,s,t,W,Q

def start():
    return (acb(0),acb(r0),acb(v0),acb((4*r0).root(3)),acb(0))

def real_part():
    state=start()
    for _ in range(24*256):
        state=extend(*state,arb(1)/256)
    ans=scaled_tail()-state[-1].real
    print("Q(0)",ans)
    assert abs(ans-arb("1.0320321794267")) < arb("4e-14")
    assert abs(ans-arb('1.0320321794'))<arb('1e-9')
    return ans

def complex_part(r,v):
    state=start()
    for _ in range(1016):
        state=extend(*state,c/1024)
    # Geometric shortening avoids the simple zero.
    for _ in range(130):
        state=extend(*state,(c-state[0])/8)
    u,_,_,_,q=state
    D=arb('2e-9')
    assert abs(u-c)<D
    A=4*(D/R)**2/(1-D/R)
    assert abs(r)+A<abs(v)*D
    M=abs(r)+D*abs(v)+A
    err=arb(0,2*D*(4*M).root(3))
    res=q+acb(err,err)
    print("Q(u*)-Q(0)",res)
    assert abs(res.imag-arb('6.260658493')) < arb('1e-9')
    assert res.imag < 2*arb.pi()-arb('0.022')
    return res

if __name__ == "__main__":
    r,v = simple_zero()
    z=complex_part(r,v)
    a=real_part()
    print("Q(u*)",z+a)
    print("pi/Im Q(u*)",arb.pi()/z.imag)
    assert abs(z+a-acb('-1.6080289004','6.2606584930')) < arb('1e-9')

