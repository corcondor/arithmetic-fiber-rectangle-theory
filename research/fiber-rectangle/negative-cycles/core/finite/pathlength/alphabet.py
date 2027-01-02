"""All arithmetic is exact. Run with stock Python, assertions enabled."""
from fractions import Fraction as Q
from itertools import permutations
if not __debug__:raise RuntimeError('Please enable asserts.')

def alphabet(d):
    D=d+1
    ab={Q(i,i-1) for i in range(2,2*D)}
    ab.update(Q(i,m) for m in (1,3) for i in range(-2*D,2*D+1))
    ab.add(Q(1,2))
    return ab-{0,1}

def verify(d):
    pool=alphabet(d)
    D=d+1
    assert len(pool)<=10*D
    assert max(max(abs(p.numerator),p.denominator) for p in pool)<=2*D
    def motion(x,y):
        v=set()
        for i,j in permutations(range(len(x)),2):
            a,b=x[i]-x[j],y[i]-y[j]
            assert a and b
            if a!=b:
                p=Q(a,a-b)
                assert p in pool
                v.add(p)
        return v
    seen=motion([j*j for j in range(D+1)],list(range(D+1)))
    pos=[0,1]+list(range(-D,0))+list(range(2,D+1))
    for i in range(2,len(pos)-1):
        y=pos.copy()
        y[i],y[i+1]=y[i+1],y[i]
        seen|=motion(pos,y)
    assert -1 in pool
    print('depth',d,'candidate poles',len(pool),'actually used',len(seen|{-1}),
          'max height',max(max(abs(p.numerator),p.denominator)for p in seen))

def bezout(a,b):
    old,r,c,f=1,0,0,1
    while b:
        q,a,b=a//b,b,a%b
        old,r,c,f=r,old-q*r,f,c-q*f
    return a,old,c

def solve(a,primes):
    g=0
    co={}
    for p in primes:
        if p>a+1:break
        g,u,v=bezout(g,p**a-1)
        co={k:z*u for k,z in co.items()if z*u}
        if v:co[p]=v
        if g==1:break
    assert sum(z*(k**a-1)for k,z in co.items())==1
    return co

if __name__=='__main__':
    for d in (1,2,3,5,10,14,25,50):verify(d)
    W=1024
    pp=[i for i in range(2,W+2) if all(i%j for j in range(2,i)if j*j<=i)]
    needed=0
    for a in range(1,W+1):
        c=solve(a,pp)
        needed=max(needed,max(c))
        p=max(q for q in pp if q<=a+1)
        assert needed==p
        if a+1==p:
            assert all(pow(t,a,p)==1 for t in range(1,p))
            assert c.get(p,0)%p
        if a<=9:print('mode',a,'integral coefficients',c)
    print(W,'modes, max required power',needed,'primes',len(pp),
        'necessary at this degree at least',sum(1 for i in pp if i*i>W+1))
