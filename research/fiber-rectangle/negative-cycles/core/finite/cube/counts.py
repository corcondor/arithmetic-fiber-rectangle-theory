"""Compare cardinalities on two covers, three elliptic curves and two phase settings."""
from math import isqrt
from collections import Counter

def primes(upper):
    return [p for p in range(5,upper+1)
            if all(p%i for i in range(2,isqrt(p)+1))]

def chi(x,p):
    t=pow(x%p,(p-1)//2,p)
    return t if t<2 else -1

def trial(p):
    squares=set(x*x%p for x in range(1,p))
    def e(x):
        if not x%p:return 0
        return 1 if x%p in squares else -1
    def elliptic(a):return 1+sum(1+e(x**3+a*x) for x in range(p))
    A,B,D=map(elliptic,[-1,3,27])
    C=1+sum(1+e(x**7-x) for x in range(p))
    assert C==A+B+D-2*(p+1)
    assert D-(p+1)==e(3)*(B-(p+1))
    for d in [1,481]:
        if d%p==0:continue
        u=e(d)
        T=sum((1+e(x**3+3*x))*(1+u*e(x*x+4)) for x in range(p))+1+u
        t=p+1-T
        a=p+1-A
        b=p+1-B
        assert t==u*a+(1+e(3*d))*b
        assert t==u*a+(1+e(-3*d))*b
        if e(-3*d)>0:
            assert (T-(1+u))%3==0
        else:
            assert T==p+1-u*a
        if u==-1:
            assert C+T==2*B
    return A,B,D,C,T if 481%p else None

def powers(t,p):
    a,b=2,t
    while True:
        yield b
        a,b=b,t*b-p*a

def deck41():
    # Points on d H^2 = R^2+4, T^2=R^3+3R, d nonsquare.
    # Choose sqrt(-3d)=19. The formula descends to the R,H,T model.
    p,d,u=41,481,19
    points={(r,h,t) for r in range(p) for h in range(p)
            if (d*h*h-r*r-4)%p==0 for t in range(p) if (t*t-r**3-3*r)%p==0}
    assert len(points)==36
    def turn(P):
        r,h,t=P
        return ((-r+u*h)*21%p,(-h+u*r*pow(d,-1,p))*21%p,t)
    cycles=set()
    for P in points:
        Q=turn(P)
        S=turn(Q)
        assert P!=Q and Q in points and S in points and turn(S)==P
        cycles.add(tuple(sorted((P,Q,S))))
    assert len(cycles)==12
    # The invariant coordinates are T, (R^2+1)*H and R^3+3R=T^2.
    fibres=Counter((t,(r*r+1)*h%p) for r,h,t in points)
    assert set(fibres.values())=={3} and len(fibres)==12
    assert all((d*w*w-t**4-4)%p==0 for t,w in fibres)
    quotient=sum(1 for t in range(p) for w in range(p) if (d*w*w-t**4-4)%p==0)
    assert quotient==52
    assert all(len({(t,(r*r+1)*h%p) for r,h,t in cyc})==1 for cyc in cycles)
    print('41 twist',len(points),'order-three orbits',len(cycles),
          'quotient points',quotient,'empty fibres',quotient-len(cycles))
    print('invariant pairs (T,H*(R^2+1))',*sorted(fibres))

def phases41():
    p=41
    def table(a,b):
        return Counter((a*x**4-b*y**4)%p for x in range(p) for y in range(p))
    for d,constant,root in [(1,123,-10),(3,-41,-8)]:
        q=table(37,d*37)+table(5,d*5)
        z,yes,no=q[0],q[1],q[3]
        assert all(q[t]==(yes if chi(t,p)>0 else no) for t in range(1,p))
        assert 2*z-yes-no==4*constant and yes-no==4*root
        print('phase multiplier',d,'counts zero,square,nonsquare',z,yes,no,
              'mean',constant,root)
if __name__=='__main__':
    ps=primes(1000)
    print('p E_-1 E_3 E_27 C_1 C_481')
    for p in ps:
        row=trial(p)
        if p in [5,7,11,17,41,79,97]:print(p,*row)
    print('tested',len(ps),'primes including',len(ps)-2,'for both covers')
    assert trial(41)==(32,34,50,32,36)
    deck41()
    phases41()
    print('degree a b trace(C_1) trace(C_481)')
    for j,a,b in zip(range(1,65),powers(10,41),powers(8,41)):
        c=a+(1+(-1)**j)*b
        f=(-1)**j*a+2*b
        assert c==a*(1 if j%2 else 3 if j%4==0 else -1)
        if j%2==0:assert b==(-1)**(j//2)*a and c==f
        if j<=8:print(j,a,b,c,f)
