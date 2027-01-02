"""Checks of the exact two-row condition. Python 3.10+, standard library."""
from math import comb, factorial, gcd
from reflection import tower, exact, interpolate, divide, value


def modulus(m):
    return 2*(4*m*m-1)*3**((m-2)//3)


def coefficient(m):
    return -4*m**4-4*m**3+14*m*m+7*m-1


def physical(m, a):
    def f(c):
        return list(tower(m,c,2-2*c))[-1][1]
    u=interpolate(f(c) for c in range(1,2*m+4))
    u[1]+=a
    return divide(divide(u,0),-m)


def check(m,u):
    d=2*m-1
    dm=2*m+1
    e=(m-2)//3
    v=3**((m-1)//3)
    z=exact(u,2*d*3**e)
    s=exact(3**e*coefficient(m)*z,dm)
    assert s%v==u%v==0 and (u*m*(2-m))%(d*v)==0
    def change(c,q):
        return (-u*(1+m+m*c+m*c*c)
                -q*exact(u*m*(2-m)*(2*c+m-1),d)+q*(q+d)*s)
    for c in range(3):
        for q in range(3):
            assert change(c,q)==change(1-m-c,-d-q)
    assert 2*(2*m-1)*3**e*z==u
    assert change(2,2)==-2*m*m*(m+1)*u
    assert (4*coefficient(m)+3)%dm==0
    assert gcd(coefficient(m),dm)==v//3**e
    for j in (1,2):
        count=comb(m+1,2*j)*comb(m+1-2*j,j+1)
        assert factorial(m+1)%count==0
    return s


if __name__=='__main__':
    for m in (6,7,8,10,13,14,16,19):
        check(m,modulus(m))
    a=[0]+[x for x,_ in tower(20,2,0)]
    assert [a[i]%13 for i in (6,7,19,20)]==[12,12,8,6]
    print("a_6,a_7,a_19,a_20 mod 13:",*[a[i]%13 for i in (6,7,19,20)])
    for m in (13,14):
        p=physical(m,a[m])
        assert value(p,1)==a[m]!=0
        u=exact(a[m],m+1)
        s=check(m,u)
        p[0]-=u
        p[2]-=m*u
        second=value(divide(divide(p,1),1),1)
        assert second and len(p)==2*m+1
        print("m, u, divisor, quotient",m,u,modulus(m),exact(u,modulus(m)))
        print("delta S, quadratic coefficient",s,second)
    print("PASS")
