"""Exact finite check of the 5-sections. See pp. 26-29."""
import ternary as core

def ex(z,m):
    h=Q(z+m)
    co={}
    for i,k in enumerate(h.u.coeffs()):
        j=i+h.b+1
        if not j or not k: continue
        y=-int(k)
        c=j
        while not c%5:
            assert not y%5
            y//=5;c//=5
        co[j]=y*pow(c,-1,M)%M
        assert not co[j]%5
    assert max(map(abs,co))<5**(8-3)
    co[0]=-sum(co.values())
    v=sum((R(x,j)for j,x in co.items()),R(0))
    return 1+v+(v**2)*pow(2,-1,M)
def section(P,d,prec):
    # Coefficients in W=1-t^5 after removing the common W^d.
    out={}
    from functools import lru_cache
    from math import comb
    @lru_cache(None)
    def turn(r,i):
        X=F([0,1])
        W=1-X
        J=W**r*(W**5-1+X**5)**i
        return [(k,int(c)) for k,c in enumerate(F([int(J[j]) for j in range(0,len(J),5)])(1-X).coeffs())]
    for r,x in enumerate(P.u.coeffs()):
        if not int(x)%prec:continue
        q,l=divmod(r+P.b,5)
        h=q+d
        for i,b in enumerate([1,h,h*(h-1)//2]):
            if (5**i*b*int(x))%prec==0: continue
            for k,v in turn(l,i):
                j=q-i+k
                out[j]=(out.get(j,0)+v*b*int(x))%prec
    return sorted((k,v)for k,v in out.items()if v)

def main():
    global M,F,R,U,t,Q,vec,lift,trajectory
    core.ring(8)
    M,F,R,U,t=core.M,core.F,core.R,core.U,core.t
    Q,vec,lift,trajectory=core.Q,core.vec,core.lift,core.trajectory
    a=trajectory(8)
    inv=R(1,-1)
    for i in range(7):
        inv+=R(1,-1)*(1-inv*a)
    for tau in (0,-2):
        q,l=vec(tau)
        y=-(a.d()*inv).d()*q[2]*pow(int(q[2].u(1)),-1,M)*t**(-tau)
        test=section(y,0,5)
        assert test==([(0,3),(1,2)] if tau==0 else [(0,4),(1,1)])
        print('tau',tau,test)
    z0=lift(-1,0,8,a)[1]
    expected=[(2,2,1,0),(2,1,0,2),(2,0,1,2),(2,4,4,0),(2,3,4,1)]
    for u in range(1,21):
        n=5*u
        q,z,d,bad,hist=lift(-1,u,8,a)
        r=z-z0
        i=n
        g=1
        while not i%5:g*=5;i//=5
        assert all(int(x)%g==0 for x in r.u.coeffs())
        V=R(F([int(x)//g for x in r.u.coeffs()]),r.b)*pow(i,-1,M)
        P=t*(1-a)*(1-n)*pow(2,-1,M)*ex(z,n-1)*V
        zed=section(P,d//5,125)
        want=[(j-2,25*c) for j,c in enumerate(expected[u%5]) if c]
        assert zed==want
        assert (d-25*u)%125==0
        print('u',u,'row after division by 25',*expected[u%5])
if __name__=='__main__':
    main()
