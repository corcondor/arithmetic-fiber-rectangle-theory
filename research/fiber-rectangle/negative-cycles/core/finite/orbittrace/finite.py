from flint import nmod_poly as poly
from sympy import primerange
from build import run
def factors(p):
    x=poly([0,1],p)
    T=1250*x**2-9375*x+14553
    for f,e in sorted(T.factor()[1],key=lambda q:repr(q[0])):
        assert e==1
        d=f.degree()
        yield [p,d]+[int(g[i]) for g in (f,x%f) for i in range(d)]


P=poly
import math
def interpolate(v,p):
    n=len(v); a=P([],p); b=P([1],p); x=P([0,1],p)
    for i,r in enumerate(v):
        a+=b*((r-int(a(i)))*pow(math.factorial(i),-1,p)%p)
        b*=x-i
    assert all(int(a(i))==j for i,j in enumerate(v))
    return a
def unpack(s):
    return list(map(int,s.split(',')))
def test(line):
    sp=line.strip().split();p,d=map(int,sp[:2]);z=unpack(sp[2]);f=(p-1)//6
    H,C=[tuple(interpolate(v,p) for v in zip(*(unpack(x) for x in sp[j::2]))) for j in (4,5)]
    def norm(a):
        if d==1:return a[0]
        x,y=a
        return x*x+(x*y*9375+y*y*14553)*pow(1250,-1,p)
    h,c=norm(H),norm(C)
    assert h.degree()==f*d and c.degree()<f*d
    ok=any(unpack(sp[3]))
    return p,d,z,ok,h.gcd(c).degree(),h.gcd(h.derivative()).degree(),c.degree()

if __name__=="__main__":
    primes=[p for p in primerange(13,458) if p%6==1]
    rows=[v for p in primes for v in factors(p)]
    lines=run('finite',rows)
    print("p deg(z) z row5_nonzero gcd(H,C) gcd(H,H') deg(C) (degrees for norms)")
    assert len(lines)==len(rows)
    for line,r in zip(lines,rows):
        p,d,z,ok,g,j,l=test(line)
        assert [p,d]+z==r[:2]+r[2+d:]
        assert ok and g==0 and j==int(p==79) and l==d*(p//6-1)
        print(p,d,z,ok,g,j,l)
    print("primes",len(primes),"geometric values of z",2*len(primes))
