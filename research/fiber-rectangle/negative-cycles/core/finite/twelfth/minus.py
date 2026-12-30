"""Every m = -1 mod 11. Python 3.10+, standard library, assertions enabled.
python3 -B minus.py         # Cartier periods and Strassmann bounds
python3 -B minus.py --long  # also certify the new algebraic equation
"""
from math import comb
from pathlib import Path
import sys

base = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(base / name) for name in ("sixth","seventh","eleventh")]
from lift import convolution
from eleven import Poly, p
import eleven
import all11

ROWS = ("0000000000003 000A286202350 006370016676A 02A70389369A4 "
        "58904375A7163 9054A2AA998A8 A470181A83179 98628345A21A9 "
        "0000000000001")


def polynomial(rows):
    return Poly({(i,j):int(c,11) for i,row in enumerate(rows.split())
                 for j,c in enumerate(row)})


def shift(P):
    # Q(X,z) = X^(-4) P(X, X*(9+z))
    a = {}
    for (i,j),c in P.t.items():
        assert i+j>=4
        for k in range(j+1):
            key = (i+j-4,k)
            a[key] = a.get(key,0) + comb(j,k)*c*pow(9,j-k,p)
    Q = Poly(a)
    assert (0,0) not in Q.t and Q.t[0,1]==10
    return Q


def beta(n,mod=11):
    p=mod
    f,K=ordinaryF(n,p)
    def mul(a,b):return convolution(a,b,p)[:n]
    def der(a):return [(i+1)*z%p for i,z in enumerate(a)]
    W2=mul(f,f)
    V=mul(f,der(f))
    B=[(a-pow(2,-1,p)*b)%p for a,b in zip(mul(W2,der(V)),mul(V,V))]
    return B,K
def solveC(t,K,B,mod=11):
    h=B[:]
    w=[0]*len(h)
    def solve(left,right):
        if right == left + 1:
            i = left + 1
            w[left] = -2*i*(i+t+1)*h[left]%mod
            return
        mid=(right+left)//2
        solve(left,mid)
        c=convolution(w[left:mid],K[:right-left-1],mod)
        for j in range(mid,right):
            h[j]=(h[j]+c[j-left-1])%mod
        solve(mid,right)
    solve(0,len(h))
    return [0]+h
def ordinaryF(n,mod):
    """Compute W=xF with F=1+x F G, G_i=-(i+2)(2i+1)[x^i]F^2/2."""
    f,g,k = ([0]*n for _ in range(3))
    f[0] = 1
    half=pow(2,-1,mod)

    def solve(l,r):
        if r==l+1:
            # k[l] has terms with both indices strictly less than l.
            k[l]=(k[l]+(2*f[l] if l else 1))%mod
            g[l]=-(l+2)*(2*l+1)*k[l]*half%mod
            return
        m=(l+r)//2
        solve(l,m)
        # Accumulate the products whose larger index lies in [l,m).
        # Only indices < r-l on the other factor can contribute.
        for dest,a,b,shift in ((k,f,f,0),(f,f,g,1)):
            for u,v,end in ((a,b,m),(b,a,l)):
                c=convolution(u[l:m],v[:min(end,r-l)],mod)
                for j in range(m,min(r,l+shift+len(c))):
                    dest[j]=(dest[j]+c[j-l-shift])%mod
        solve(m,r)
    solve(0,n)
    cube = convolution(f,k,mod)[:n]
    return f,cube


def long_check(P):
    eleven.check()
    data = eleven.load()
    assert all11.degree(data["P"]) == (5,12)
    for key in ["Q"] + ["R"+str(i) for i in range(p)]:
        d,e = all11.degree(data[key])
        assert d<=4 and e<=11
    assert all11.degree(P)==(8,12)
    bound = 12*(8+12*170)+5*12*374
    assert bound == 47016
    B,K = beta(p*bound,p)
    C = solveC(-1,K,B)
    Z = ([0]+C)[::p]
    assert len(Z)==bound+1 and Z[:2]==[0,9]
    v = [0]*(bound+1)
    g = [1]
    for j in range(13):
        for (i,k),c in P.t.items():
            if k==j:
                for a,x in enumerate(g[:bound+1-i]):
                    v[a+i] += c*x
        if j<12:
            g = convolution(g,Z,p)[:bound+1]
    assert all(z%p==0 for z in v)
    print("Z equation verified through X^%d, series through x^%d"%(bound,p*bound))
    return Z


def diag(A,D,n):
    c = {}
    for i in range(n+1):
        for j in range(n+1):
            a = A.t.get((i,j),0)
            for (k,l),b in D.t.items():
                if k+l and k<=i and l<=j:
                    a -= b*c[i-k,j-l]
            c[i,j] = a*pow(D.t[0,0],-1,p)%p
    return [c[i,i] for i in range(n+1)]


def orbit(P,shifted,n):
    D = Poly({(i,i+j-1):c for (i,j),c in P.t.items()})
    A = Poly({(i,i+j):j*c for (i,j),c in P.t.items()})
    if shifted:
        A = Poly({(1,1):1})*(9*D+A)
    E = D
    for _ in range(9):
        E = E*D
    rows = []
    for h in range(1,23):
        rows.append(diag(A,D,n))
        if h==2:
            anchor = A
        if h==22:
            assert A.t==anchor.t
        else:
            # Only bidegrees divisible by 11 are needed.
            B = {}
            for (u,v),c in A.t.items():
                for (i,j),d in E.t.items():
                    if (u+i)%p or (v+j)%p:
                        continue
                    key = ((u+i)//p,(v+j)//p)
                    B[key] = B.get(key,0)+c*d
            A = Poly(B)
    assert rows[0]==rows[20]
    return rows


# Arithmetic modulo Z^3 over F_11.
zero,one,z = (0,0,0),(1,0,0),(0,1,0)


def add(a,b):
    return tuple((x+y)%p for x,y in zip(a,b))


def mul(a,b):
    return tuple(sum(a[j]*b[i-j] for j in range(i+1))%p for i in range(3))


def scale(a,c):
    return tuple(c*x%p for x in a)


def inv(a):
    x = pow(a[0],-1,p)
    return (x,-x*x*a[1]%p,(x**3*a[1]**2-x*x*a[2])%p)


def dot(A,B,i):
    return tuple(sum(x[j]*B[i-k] for k,x in enumerate(A))%p for j in range(3))


def jets(C,H,b):
    # Every i divisible by p has correction +2 if it is an internal point.
    A = []
    V = [one]
    for i in range(1,3*p+1):
        h = dot(V,H,i)
        if i%p:
            coeff = mul(scale(add(z,scale(one,b)),2),inv(add(z,scale(one,i))))
            V.append(mul(coeff,h))
        else:
            A.append(scale(h,2*b))
            V.append(scale(h,2))
    assert A[0][0]==2*b*(H[p]-H[1])%p
    D = [dot(V[:b+l*p+1],C,b+l*p) for l in range(3)]
    if not A[0][0]:
        return D[0]
    def evaluate(coeff,x):
        return add(coeff[0],mul(x,add(coeff[1],mul(x,coeff[2]))))
    R = A[0]
    for _ in range(2):
        R = evaluate(A,mul(z,inv(R)))
    return evaluate(D,mul(z,inv(R)))


def sample(b,q,B,K):
    # Independent small-layer check of the exact reversed recurrence mod 11^3.
    # Replace z_d by p^j j! z_d at floor(d/P)=j. Only q=0,1,2 are used.
    P = p*p
    m = b*p-1+q*P
    M = p**3
    w = [1,p,2*p*p]
    values = [1]
    for d in range(1,m):
        x = sum(a*K[d-i-1]*(w[(d-1)//P]//w[i//P]) for i,a in enumerate(values))
        f = 2*(m-d)**2*(m-d+1)
        den = d if d%P else p
        while den%p==0:
            assert f%p==0
            den //= p
            f //= p
        values.append(x*f*pow(den,-1,M)%M)
    num = sum(a*B[m-d-1]*(w[q]//w[d//P]) for d,a in enumerate(values))
    return num*pow(values[q*P],-1,M)%M


def main():
    assert p==11
    P = polynomial(ROWS)
    Z = long_check(P) if sys.argv[1:] else None
    C = orbit(shift(P),True,33)
    H = orbit(polynomial(all11.TABLES[-1]),False,33)
    if Z is not None:
        for h in range(1,5):
            r = Z[::11**(h-1)][:34]
            assert r == C[h-1][:len(r)]
    print("C and H: same full Cartier numerator at h=2 and 22")
    B,K = beta(3*p*p,p**3)
    for b in range(1,p):
        a,b1,c = jets(C[0],H[0],b)
        x,y,t = [sample(b,q,B,K) for q in range(3)]
        assert x%p==a and (y-x)%p**2==p*b1 and (t-2*y+x)%p**3==2*c*p**2%p**3
    print("h=1: all ten first and second differences verified by independent paths")
    print("h    b:leading-degree,coefficient for nonunit progressions    upper")
    total = 0
    for h,(u,v) in enumerate(zip(C[:20],H[:20]),1):
        roots = []
        for b in range(1,p):
            f = jets(u,v,b)
            if v[p]!=v[1]:
                i = next(j for j,x in enumerate(f) if x)
                if i:
                    roots.append((b,i,f[i]))
            else:
                assert h==16 and f[0]
                d2,d3 = [(v[j*p]-v[j])%p for j in (2,3)]
                slope = (4*v[1]+2*d3*pow(3*d2,-1,p))*f[0]%p
                assert slope
                roots.append((p+b,1,slope))
        n = sum(i for _,i,_ in roots)
        total += n
        print(h, " ".join("%d:%d,%d"%r for r in roots) or "-", n)
    assert total==33
    print("upper per twenty consecutive h:",total)


if __name__=="__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--long"]):
        sys.exit("Run python3 -B minus.py [--long] with assertions enabled")
    main()
