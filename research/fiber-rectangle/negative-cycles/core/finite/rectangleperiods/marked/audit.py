"""Direct finite checks of the two-endpoint transfer. Standard Python >=3.10."""
from functools import cache
from itertools import permutations
from fractions import Fraction
from math import comb, factorial, prod

def grid(a,b,c):
    # c are the m+1 coefficients in order of internal positions.
    C=sum(c)
    m=len(c)-1
    assert C
    def plus(*x): return tuple(map(sum,zip(*x)))
    def sub(f,g): return tuple(x-y for x,y in zip(f,g))
    def mul(f,g):
        return tuple(sum(f[i]*g[r-i] for i in range(r+1)) for r in range(m+1))
    @cache
    def Y(v):
        a=[v]
        for j in range(m):
            a.append(sum(a[i]*a[j-i] for i in range(j+1))-C*a[j])
        return tuple(a)
    @cache
    def power(i,j,q):
        if q==0:return (1,)+(0,)*m
        return mul(sub(Y(j),Y(i)),power(i,j,q-1))
    @cache
    def F(p):
        if len(p)==2:return power(*p,b-1)
        A=lambda i,j:power(p[i],p[j],a-1)
        return plus(*[mul(sub(A(i-1,i),A(i,i+1)),F(p[:i]+p[i+1:]))
                      for i in range(1,len(p)-1)],
                    mul(sub(A(-2,-1),A(0,-1)),F(p[:-1])),
                    mul(sub(A(0,-1),A(0,1)),F(p[1:])))
    w=(0,)*(m+1)
    for order in permutations(c):
        p=[0]
        for x in order: p.append(p[-1]+x)
        w=plus(w,sub(F(tuple(p[:-1])),F(tuple(p[1:]))))
    assert all(x==0 for x in w[:m])
    return Fraction((-1)**m*prod(c)*w[m],C)

def symbol(a,b):
    d,e=a-1,b-1
    A,B=d//2,e//2
    @cache
    def F(inputs):
        m=len(inputs)
        if m==1:return inputs[0][0]**e
        total=sum(x for x,r in inputs)
        h=sum(r for x,r in inputs)+B+(m-2)*(A+1)
        f=0
        for i,(x,r) in enumerate(inputs):
            rest=inputs[:i]+inputs[i+1:]
            y=total-x
            f+=((y*(r+A)-x*(h-r))*x**d-(y*r-x*(h-r))*total**d)*F(rest)
            for j,(z,s) in enumerate(rest):
                merged=rest[:j]+rest[j+1:]+((x+z,r+s+A+1),)
                f+=x**d*(x*s-z*(r+A))*F(tuple(sorted(merged)))
        return f
    def value(c):
        m=len(c)-1
        M=e+(d+2)*(m-1)
        v=sum(x*F(tuple(sorted((y,0) for y in c[:i]+c[i+1:]))) for i,x in enumerate(c))
        return Fraction((-1)**(m+1)*2**(2*m-1)*M*prod(c)*v,sum(c))
    return value

def recurrence(a,b,m):
    d,e=a-1,b-1
    g=[0,1]
    for j in range(2,m+1):
        g.append(sum(2*comb(j-2,i-1)*i**d*(2*(j-i)-(d+2)*i)*g[i]*g[j-i]
                     for i in range(1,j)))
    y=[i**e*g[i] for i in range(1,m+1)]
    for r in range(1,m):
        z=y[1:]
        for j in range(len(z)):
            for k in range(j+1):
                i,l=r+k,j-k+1
                M=i+l
                K=2*((d+2)*i*M**d-2*i*l**d+(e-d-2)*l*(M**d-l**d))
                z[j]+=comb(j,k)*K*y[k]*g[l]
        y=z
    return y[0]

def interpolate(vals): # values at 1,2,..., normalized falling factorials
    base=[1]
    coeff=[Fraction(0)]*len(vals)
    while vals:
        b=len(base)
        for j,x in enumerate(base): coeff[j]+=vals[0]*x/factorial(b-1)
        vals=[y-x for x,y in zip(vals,vals[1:])]
        base=[x-b*y for x,y in zip([0]+base,base+[0])]
    assert all(x.denominator==1 for x in coeff)
    return list(map(int,coeff))

def normal(a,b,m,q):
    D=(a-1)*(m-1)+b-1
    R=2**(2*m-1)*(D+2*m-2)*factorial(m)
    return interpolate([q((i,)+(1,)*m)/(R*i*i) for i in range(1,D+1)])

def v(n): return (n&-n).bit_length()-1 if n else 999

def evaluate(poly,x): return sum(c*x**i for i,c in enumerate(poly))

def mod2(a,b,m):
    d,e=a-1,b-1
    A,B=d//2,e//2
    if A%2!=1 or B%2!=0: return 0
    # bitset polynomials over F_2
    def mul(x,y):
        z=0
        while y:
            r=y&-y
            z^=x<<(r.bit_length()-1)
            y^=r
        return z
    f=lambda i:sum(1<<j for j in range(i+1) if j&i==j)
    E=mul((1<<d)^2,f(d)^3)^6
    if m%2:
        g=(1<<e)^1
        for _ in range(m//2):g=mul(g,E)
        assert g&1==0
        g>>=1
        r=0
        while g:
            r0=1<<(g.bit_length()-2)
            r^=r0
            g^=mul(r0,3)
        return r
    g=mul((1<<d)^2,f(e))^(1<<(e+1))^(1<<d)
    for _ in range(m//2-1): g=mul(g,E)
    assert g&3==0
    return g>>2
def check():
    if not __debug__: raise RuntimeError('assertions required')
    grids=polys=even=0
    for a in (3,5,7,9,11,13):
        for b in (3,5,7,9,11,13):
            if a==b: continue
            A,B=(a-1)//2,(b-1)//2
            q=symbol(a,b)
            for m in range(2,8):
                if m<=4:
                    for c in ((1,)*(m+1),(2,)+(1,)*m,tuple(range(1,m+2)),(-2,3)+(1,)*(m-1)):
                        assert q(c)==grid(a,b,c)
                        grids+=1
                z=normal(a,b,m,q)
                D=(a-1)*(m-1)+b-1
                N=2**(2*m-1)*(D+2*m-2)*factorial(m)
                assert not z.pop()
                assert z[-1]==(-1)**(m+1)*prod(B-A+j*(A+1) for j in range(m-1))
                L=recurrence(a,b,m)
                assert evaluate(z,1)*4**(m-1)==(-1)**(m+1)*L
                assert (m+1)*sum(i*x for i,x in enumerate(z))==(D-2)*sum(z)
                if A%2==0:
                    assert min(map(v,z))>=(m-B%2)//2
                if m>=3:
                    r=sum((x%2)<<i for i,x in enumerate(z))
                    assert r==mod2(a,b,m)
                    if r:
                        order=m//2 if m%2==0 else m//2-1+2**v(b-1)
                        actual=next(j for j in range(len(z)) if sum(x*comb(i,j) for i,x in enumerate(z))%2)
                        assert actual==order
                    polys+=1
                if A%2 and not B%2:
                    for t in (Fraction(1,2),Fraction(-3,4),Fraction(17,6)):
                        y=q((t,)+(1,)*m)
                        assert y and v(y.numerator)-v(y.denominator)==v(N)-D*v(t.denominator)
                        even+=1
            q=None
    print('Independent two-endpoint vs symbol checks:',grids)
    print('Full mod-two identities, diagonal, derivative and degree checks:',polys)
    print('Nonintegral 2-adic specialization checks:',even)
    print('Residue classes 0 through 6 of marked exponents. 1 means odd.')
    rows=[]
    for m in range(3,31):
        h=mod2(3,5,m)
        r=0
        while h:
            r^=h&127
            h>>=7
        assert r and r.bit_count()%2==0
        if m<=16:
            print(m,format(r,'07b')[::-1])
            rows.append(r)
        else: assert rows[m-17]==r
    assert len(set(rows))==14
    q1,q2=symbol(3,7),symbol(5,3)
    R=[-34491,-59227,-25519,2377,7720,3279,465]
    for t in range(1,12):
        c=(t,1,1,1)
        expected=5376*t*t*(t-1)**2*evaluate(R,t)
        assert 77*q1(c)-157*q2(c)==expected==77*grid(3,7,c)-157*grid(5,3,c)
    assert R[-1]%11!=0 and all(evaluate(R,t)%11 for t in range(11))
    assert 2*5376*evaluate(R,1)==-1133217792
    assert 5376*R[-1]*factorial(10)*8==72571355136000
    print('16-row kernel. Interpolation, top mixed moment, double zero, and mod 11 all pass.')
    print('PASS')

if __name__=='__main__':
    check()
