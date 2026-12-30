"""Exact tests of the R and S models. Run without -O."""
from fractions import Fraction as F
from math import comb,isqrt
import orbit as o
from period import atan,data

def R(x):
    return (x-1)*(x-3)*(x-4)

def j(z):
    return 256*(1-z+z*z)**3/(z*z*(1-z)**2)

def algebra():
    assert j(F(3,2))==F(21952,9)==1728/(1-F(100,343))
    assert j(F(9,8))==F(1556068,81)
    print('j_R',j(F(3,2)),'j_S',j(F(9,8)))
    # Each identity in z below is polynomial of degree at most 4.
    for z in map(F,range(-4,7)):
        assert 27*R(z)==(3*z-8)**3-21*(3*z-8)+20
        t=4-3*z
        assert 36*z*(1-z)*(z-F(1,3))==F(4,3)*R(t)
        t=2+2*z
        assert 4*(1-z*z)*(z*z-F(1,4))==-t*R(t)/4
    for i in range(1,100):
        q=F(i,100)
        a=q/3
        d=q*(9-q*q)/(3*(3+q*q))
        for x in (1,3,4):
            m=a+d*(x-3)
            assert -1<m<1
            assert (1+m)/(1-m)==(1+a)/(1-a)*((1+q)/(1-q))**(x-3)
    print('99 rational q, 297 exact odds equations')
    q=F(1,3)
    m=[F(20*x-53,63) for x in (1,3,4)]
    assert m==[F(-11,21),F(1,9),F(3,7)]
    assert [(1+t)/(1-t) for t in m]==[F(5,16),F(5,4),F(5,2)]
    print('q 1/3 magnetizations',*m)
    e=data()
    print('p up to 10000, min, max, count E_p=0, sum R, sum S',
          min(e.values()),max(e.values()),sum(t==0 for t in e.values()),
          sum(R(t) for t in e.values()),sum(t*R(t) for t in e.values()))
    q=F(1,8)
    d=q*(9-q*q)/(3*(3+q*q))
    assert all(-1<q/3+d*(x-3)<1 and (R(x)<0)==(x==0) for x in e.values())
    print('q 1/8 all observed E_p in magnetization range')

def clocks():
    # K parameter 2/3. pi via Machin, all endpoints outward.
    a,b=atan(5)
    c,d=atan(239)
    N=570
    r=F(2,3)
    v=sum(comb(2*n,n)**2*(r/16)**n for n in range(N))
    l,h=(16*a-4*d)*v,(16*b-4*c)*(v+3*r**N)
    Q=10**110
    s=isqrt(isqrt(28*Q**4//9))
    assert 9*s**4<=28*Q**4<9*(s+1)**4
    for key,L,U in [('spin',l,h),('frozen',l*s/Q,h*(s+1)/Q)]:
        P=10**80
        lo,hi=int(L*P),int(U*P)+1
        assert hi-lo==1
        def fmt(x):
            return str(x//P)+'.'+str(x%P).zfill(80)
        print(key,'period in',fmt(lo),fmt(hi))

def levels():
    D,M=o.D,o.M
    target=isqrt(100*D*D//343)
    assert 343*target**2<100*D**2<343*(target+1)**2
    r,v,E=o.init()
    for i in range(M*o.U,M//4,-1):
        r,v,E,p=o.step(i,r,v,E)
        if i not in (2*M,M//2): continue
        t=target if i==M//2 else -target-1
        def sign(u):
            l,h=o.iv_A(i,p,E,(u,u))[0]
            assert l>t+1 or h<t
            return 1 if l>t else -1
        a,b=(i-1)*D//M,i*D//M
        assert sign(a)==1 and sign(b)==-1
        for _ in range(204):
            m=(a+b)//2
            if sign(m)>0:a=m
            else:b=m
        assert sign(a)==1 and sign(b)==-1
        _,rr,vv=o.iv_A(i,p,E,(a,b))
        print('A sign',1 if t>0 else -1)
        o.digits('u_R',(a,b))
        o.digits('x_R',o.iv_mul(rr,rr))
        o.digits('W_R',(-vv[1],-vv[0]))

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions required')
    algebra()
    clocks()
    levels()
