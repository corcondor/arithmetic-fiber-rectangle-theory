"""Two independent evaluations of the marked internal-position coefficient.
Python >=3.10, standard library, no input files. Use assertions.
"""
from functools import cache
from fractions import Fraction
from math import factorial, prod
from itertools import permutations


def grid(a,b,c):
    """Direct two-pivot formula, before extracting the highest marked power."""
    m=len(c)-1
    C=sum(c)
    assert C
    def sub(f,g):
        return tuple(x-y for x,y in zip(f,g))
    def mul(f,g):
        return tuple(sum(f[i]*g[k-i] for i in range(k+1)) for k in range(m+1))
    @cache
    def Y(t):
        f=[t]
        for k in range(m):
            f.append(sum(f[i]*f[k-i] for i in range(k+1))-C*f[k])
        return tuple(f)
    @cache
    def power(j,k,d):
        y=sub(Y(k),Y(j))
        z=(1,)+(0,)*m
        for _ in range(d): z=mul(z,y)
        return z
    @cache
    def F(P):
        if len(P)==2: return power(*P,b-1)
        G=lambda i,j: power(P[i],P[j],a-1)
        terms=[mul(sub(G(i-1,i),G(i,i+1)),F(P[:i]+P[i+1:]))
               for i in range(1,len(P)-1)]
        terms += [mul(sub(G(-2,-1),G(0,-1)),F(P[:-1])),
                  mul(sub(G(0,-1),G(0,1)),F(P[1:]))]
        return tuple(map(sum,zip(*terms)))
    total=[0]*(m+1)
    for order in permutations(c):
        p=[0]
        for x in order: p.append(p[-1]+x)
        f=sub(F(tuple(p[:-1])),F(tuple(p[1:])))
        for i,v in enumerate(f): total[i]+=v
    assert not any(total[:-1])
    return Fraction((-1)**m*prod(c)*total[m],C)


def symbol_test(a,b):
    d,e=a-1,b-1
    @cache
    def F(inputs):
        k=len(inputs)-1
        if k==0: return inputs[0][0]**e
        C=sum(x for x,s in inputs)
        v=sum(s for x,s in inputs)+e+(k-1)*(d+2)
        t=0
        for i,(x,s) in enumerate(inputs):
            rest=inputs[:i]+inputs[i+1:]
            y=C-x
            t += (x**d*(y*(s+d)-x*(v-s))-C**d*(y*s-x*(v-s)))*F(rest)
            for j,(z,r) in enumerate(rest):
                merged=rest[:j]+rest[j+1:]+((x+z,s+r+d+2),)
                t+=x**d*(x*r-z*(s+d))*F(tuple(sorted(merged)))
        return t
    def Q(c):
        m=len(c)-1
        M=e+(m-1)*(d+2)
        t=sum(x * F(tuple(sorted((y,0) for y in c[:i]+c[i+1:])))
              for i,x in enumerate(c))
        return Fraction((-1)**(m+1)*2**m*M*prod(c)*t,sum(c))
    return Q


def coeff(a,b,m):
    d,e=a-1,b-1
    D=e+(m-1)*d
    h=D+2*m
    return (-1)**(m+1)*2**m*(h-2)*factorial(m)*prod(e-d+j*(d+2) for j in range(m-1))


def top(vals):
    r=len(vals)-1
    for _ in range(r): vals=[y-x for x,y in zip(vals,vals[1:])]
    return vals[0]/factorial(r)


def check():
    if not __debug__: raise RuntimeError("Enable assertions")
    for a,b in [(3,5),(3,7),(5,3),(7,3),(5,7),(3,3)]:
        sym=symbol_test(a,b)
        for m in range(2,5):
            D=(m-1)*(a-1)+b-1
            vals=[]
            for j in range(1,D+3):
                c=(j,)+(1,)*m
                p=grid(a,b,c)
                assert p==sym(c)
                vals.append(p)
            assert top(vals)==0 and top(vals[:-1])==coeff(a,b,m)
            c=tuple(range(1,m+2))
            assert grid(a,b,c)==sym(c)
    print('Two-pivot grid and symbol agree. Top coefficients PASS')
    rows=[]
    for a,b in ((3,7),(5,3)):
        C=coeff(a,b,3)
        Q=symbol_test(a,b)
        vals=[Q((j,1,1,1)) for j in [1,2,Fraction(1,2)]]
        rows.append([C,C*factorial(10)*8,*vals])
    assert rows[0][2] == 2*14*6*60288 and rows[1][2]==2*14*6*29568
    print('Rows F, G, 77 F - 157 G. Columns [t^10]Q, mixed moment, Q(1), Q(2), Q(1/2)')
    kern=[77*x-157*y for x,y in zip(*rows)]
    assert kern[2]==0 and kern[1]==72571355136000
    for row in [*rows,kern]: print(*row)
    R=[-34491,-59227,-25519,2377,7720,3279,465]
    ev=lambda t:sum(c*t**i for i,c in enumerate(R))
    for t in range(1,12):
        f,g=(grid(a,b,(t,1,1,1)) for a,b in ((3,7),(5,3)))
        assert 77*f-157*g == 5376*t**2*(t-1)**2*ev(t)
    mod=[ev(t)%11 for t in range(11)]
    assert 0 not in mod and R[-1]%11
    assert 2*5376*ev(1)==-1133217792
    print("R modulo 11:",*mod)
    print("Second derivative:",2*5376*ev(1))
    print("Kernel polynomial and rational separation PASS")

if __name__=="__main__":
    check()
