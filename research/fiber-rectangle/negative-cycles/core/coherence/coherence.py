"""Integer and rational checks for the active-spin channel and optimal measurements.

Original idea by Yuta Shibahara. Joint research by Yuta Shibahara and AI.
Run with python -B coherence.py. No packages or input files are needed.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, prod, factorial

if not __debug__:
    raise RuntimeError("Leave assertions enabled")


def signs(k):
    return list(product((1,-1), repeat=k))


def tables():
    A = signs(4)
    return tuple([v for v in A if prod(v) == e]+[(-1,)*4] for e in (1,-1))


def sectors(T):
    # Evaluate the energy of the entire signed complete graph, bond by bond.
    B = signs(len(T))
    output = []
    for s in signs(4):
        row = []
        for w in B:
            z = s+w
            e = sum((1 if j < 4 else (-1 if i >= 4 else -T[j-4][i]))*z[i]*z[j]
                    for j in range(len(z)) for i in range(j))
            row.append(e)
        output.append(row)
    return output


def mul(A,B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]


def combine(A,B,c):
    return [[a+c*b for a,b in zip(r,s)] for r,s in zip(A,B)]


def cmul(X,Y):
    A,B = X
    C,D = Y
    return combine(mul(A,C),mul(B,D),-1),combine(mul(A,D),mul(B,C),1)


def expected_powers(sig):
    # Powers of eigenvalues of 16 rho, from the two predicted quadratic factors.
    sums = [0]*17
    for s in (F(3,32),F(1,32)):
        a,b = (3,2-s) if sig == 1 else (2,1-s)
        ps = [2,a]
        for i in range(2,17):
            ps.append(a*ps[-1]-b*ps[-2])
        sums = [x+y for x,y in zip(sums,ps)]
    return [s+(6+2*2**j+4*(j==0) if sig==1 else 12) for j,s in enumerate(sums)]


def special(sig,H):
    # Sum phases exp(-i pi d/8). Every difference is divisible by 4.
    re,im = [],[]
    for a in H:
        r,c = [],[]
        for b in H:
            assert all((u-v)%4==0 for u,v in zip(a,b))
            counts = Counter(((v-u)//4)%4 for u,v in zip(a,b))
            r.append(counts[0]-counts[2])
            c.append(counts[1]-counts[3])
        re.append(r)
        im.append(c)
    # 8192 rho = re+i im. Check all coefficients of the characteristic polynomial
    # via Newton sums. No numerical tolerance or eigensolver appears here.
    m = re,im
    for i,x in enumerate(expected_powers(sig)[1:],1):
        if i>1:
            m = cmul(m,(re,im))
        assert sum(m[1][j][j] for j in range(16)) == 0
        assert sum(m[0][j][j] for j in range(16)) == x*512**i
    print("packet",sig,"16 Newton sums OK, purity",expected_powers(sig)[2]/256)
    return re,im


def all_times():
    plus,minus = tables()
    A,B = sectors(plus),sectors(minus)
    hidden = 0
    for i,s in enumerate(signs(4)):
        for j,t in enumerate(signs(4)):
            a = Counter(x-y for x,y in zip(A[i],A[j]))
            b = Counter(x-y for x,y in zip(B[i],B[j]))
            assert (a==b) == (i+j!=15)
            hidden += a==b
            if i+j==15:
                for T,hist in ((plus,a),(minus,b)):
                    q = [sum(x*y for x,y in zip(s,v)) for v in T]
                    # Independent cosine product as an integer Laurent polynomial.
                    terms = Counter({0:1})
                    for x in q:
                        step = Counter()
                        for j0,u in terms.items():
                            for inc in (-2*x,2*x):
                                step[j0+inc] += u
                        terms = step
                    assert terms==hist
            for r in range(5):
                moment = sum((a[j0]-b[j0])*j0**r for j0 in a.keys()|b.keys())
                assert moment == (-512*factorial(4)*512*prod(s) if r==4 and i+j==15 else 0)
    print("Full 13-site energy lists checked. Identical Laurent polynomials",hidden,"of 256")
    r,s = special(1,A)
    t,u = special(-1,B)
    assert s==u
    d = combine(r,t,-1)
    main = [(-1,0,1,0,-1)[a.count(-1)] for a in signs(4)]
    assert all(x==(512*main[i] if i+j==15 else 0)
               for i,row in enumerate(d) for j,x in enumerate(row))
    assert sum(abs(d[i][15-i]) for i in range(16))==8192//2
    assert sum(main[i]*d[i][15-i] for i in range(16))==8192//2
    print("pi/8. Product distance 1/4. Parity along (X+Y)/sqrt(2) contrast 1/2.")


def printed_range(x,y,places):
    den = 10**places
    k = int(x*den)
    assert 0 <= k == int(y*den)
    return str(k//den)+"."+str(k%den).zfill(places)


def optimum():
    # The maximizer in the folded coordinate c belongs to (0,1/2).
    def slope(x):
        f = (1-2*x*x)**2-x**8
        df = -8*x*(1-2*x*x)-8*x**7
        return df*(2+2*x-x*x)+f*(2-2*x)
    l,h = F(0),F(1,2)
    for _ in range(260):
        x = (l+h)/2
        if slope(x)>0:
            l = x
        else:
            h = x
    assert slope(l)>0>slope(h)
    def area(x):
        return 2+2*x-x*x
    def contrast(x):
        return (1-2*x*x)**2-x**8
    low = area(l)*contrast(h)/8
    high = area(h)*contrast(l)/8
    assert F(1,4)<low<high<F(1,2)
    print("Optimum in c",printed_range(l,h,60))
    print("Product with joint measurement, distance",printed_range(low,high,60))
    print("Equal-prior success",printed_range((1+low)/2,(1+high)/2,60))


def packets():
    for h in range(4,129,2):
        a,M = h//2,1<<(h-1)
        weights = [[(k,comb(h,a-k)) for k in range(-a,a+1) if k%2==e] for e in (0,1)]
        for L in weights:
            assert sum(v for k,v in L)==M
            assert sum(k*k*v for k,v in L)==M*h//4
        l0,l1 = [sum(v for k,v in weights[0] if k%4==i) for i in (0,2)]
        assert (l0,l1)==(M//2+2**(a-1),M//2-2**(a-1))
        assert sum(v*abs(k) for k,v in weights[1])==h*comb(h-2,a-1)
        if h <= 16:
            assert F(M*l0,2**(M+1))<=F(3,32)
            assert F(M*l1,2**(M+1))<F(3,32)
    print("4 through 128 rows. Parity counts, second and absolute first moments OK.")


if __name__=="__main__":
    all_times()
    optimum()
    packets()
