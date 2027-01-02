"""Exact level-one trace, Fourier coefficients and Cartier checks. Python 3.10+."""
from fractions import Fraction as F
from functools import cache
from math import comb, lcm
from pathlib import Path
import sys

base=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(base/p) for p in ('fourth','eleventh')]
from intervals import lie
from layers import kernel, U_series


def mul(a,b,n=None):
    """Ascending polynomials or series through degree n."""
    size=len(a)+len(b)-1 if n is None else n+1
    out=[0]*size
    for i,x in enumerate(a):
        if i>=size:
            break
        if x:
            for j,y in enumerate(b[:size-i]):
                out[i+j]+=x*y
    return out


def centered(r):
    # At C=1,D=2z we store twice each marked point to keep integers.
    v=[[comb(2*k,k)//(k+1)*(2*i-r)**(k+1) for k in range(r-1)]
       for i in range(r+1)]
    @cache
    def sq(i,j):
        t=[x-y for x,y in zip(v[i],v[j])]
        return mul(t,t)
    @cache
    def rec(I):
        if len(I)==2:
            a=sq(*I)
            return mul(a,a)
        res=[0]*((2*len(I))*(r-2)+1)
        for k,i in enumerate(I):
            a=sq(I[k-1],i)
            b=sq(i,I[(k+1)%len(I)])
            w=mul([x-y for x,y in zip(a,b)],rec(I[:k]+I[k+1:]))
            assert len(w)==len(res)
            res=[x+y for x,y in zip(res,w)]
        return res
    out=rec(tuple(range(r+1)))
    assert not any(out[:r-1]) and not any(out[r::2])
    K=((2*r+2)*(r-2)-(r-1)+((r-1)%2))//2
    return [F(out[i],1<<(2*r+2+i)) if i<len(out) else F(0)
            for i in (r-1+2*j for j in range(K+1))]


def trace(b):
    K=len(b)-1
    # u(t)=sum b_j t^(K-j) 3^j (1-t)^j
    u=[F(0)]*(K+1)
    for j,c in enumerate(b):
        for i in range(j+1):
            u[K-j+i]+=(-1)**i*comb(j,i)*3**j*c
    # Trace of the powers of the three roots of t(4t-3)^2=X.
    d=(K+1)//3
    P=[[F(x)]+[F(0)]*d for x in (3,F(3,2),F(9,8))]
    while len(P)<=K+1:
        P.append([(24*P[-1][i]-9*P[-2][i]+(P[-3][i-1] if i else 0))/16
                  for i in range(d+1)])
    f=[sum(x*(4*P[j+1][i]-P[j][i]) for j,x in enumerate(u))/3
       for i in range(d+1)]
    # R(J)=(J/1728)^d f(1728/J)
    R=[f[d-i]/1728**i for i in range(d+1)]
    for x in R:
        a=x.denominator
        for p in (2,3):
            while a%p==0:
                a//=p
        assert a==1
    return R


def three_markings(b,R):
    K=len(b)-1
    d=len(R)-1
    for z in (0,1,2,3,4,5):
        roots=[F(3*t,4*(3+z*z)) for t in (4,(1+z)**2,(1-z)**2)]
        X=roots[0]*(4*roots[0]-3)**2
        assert all(t*(4*t-3)**2==X for t in roots)
        direct=sum((4*t-1)*sum(c*t**(K-h)*(3*(1-t))**h
                     for h,c in enumerate(b)) for t in roots)/3
        assert direct==sum(c*1728**k*X**(d-k) for k,c in enumerate(R))


def series(n):
    s1,s3,s5=[[0]*(n+1) for _ in range(3)]
    for i in range(1,n+1):
        for j in range(i,n+1,i):
            s1[j]+=i
            s3[j]+=i**3
            s5[j]+=i**5
    A=[1]+[240*t for t in s3[1:]]
    B=[1]+[-504*t for t in s5[1:]]
    # P=q/Delta by its Euler product.
    P=[1]
    for i in range(1,n+1):
        t=24*sum(x*y for x,y in zip(s1[1:i+1],P[::-1]))
        assert t%i==0
        P.append(t//i)
    C=mul(A,A,n)
    V=[1]
    for i in range(1,n+1):
        V.append(C[i]-sum(x*y for x,y in zip(B[1:i+1],V[::-1])))
    J=mul(mul(C,A,n),P,n)
    W=J[:]
    W[1]-=1728
    assert mul(W,V,n)==[(1-i)*x for i,x in enumerate(W)]
    # x=1/(j-1728)=q/W
    x=[0,1]
    for i in range(1,n):
        x.append(-sum(a*b for a,b in zip(W[1:i+1],x[:0:-1])))
    return J,V,x


def val(x,p):
    assert x
    t=0
    while x%p==0:
        x//=p
        t+=1
    return t


def fourier(n=256):
    dmax=40
    J,V,_=series(n+dmax)
    assert V[1:3]==[984,574488]
    # Coefficient k is shifted by k for (q*j)^k.
    powers=[[1]+[0]*(n+dmax)]
    for _ in range(dmax):
        powers.append(mul(powers[-1],J,n+dmax))
    print('r, 4(K+1), d, L_r, strict absolute-error exponents at n=224,256')
    for r,L,_ in lie(10):
        if r<5:
            continue
        b=centered(r)
        R=trace(b)
        three_markings(b,R)
        d=len(R)-1
        assert d<=dmax
        assert b[0]==L==sum(c*1728**k for k,c in enumerate(R))
        den=lcm(*(x.denominator for x in R))
        scale=den*lcm(*range(1,d+1))
        # Direct product V R(j), scaled to use integer convolution.
        C=[int(x*scale) for x in R]
        base=[sum(C[k]*powers[k][m+k] for k in range(max(0,-m),d+1))
              for m in range(-d,n+1)]
        h=mul(V,base,n+d)
        assert h[d]==L*scale
        # Independent split using the polynomial primitive.
        t=0
        A=[0]*(d+1)
        for k in range(d,0,-1):
            t=1728*t+C[k]
            assert t%k==0
            A[k]=t//k
        assert 1728*t+C[0]==L*scale
        for m in range(-d,n+1):
            z=sum(A[k]*powers[k][m+k] for k in range(max(1,-m),d+1))
            assert h[d+m]==(L*scale*V[m] if m>=0 else 0)-m*z
        margins=[]
        for m in (224,256):
            err=abs(h[d+m]-L*scale*V[m])
            assert err and err<scale*V[m]
            margins.append(len(str((scale*V[m]-1)//err))-1)
        print(r,4*len(b),d,L,*margins)
        for p in (2,3,5,7,11,13,17,41):
            mp=2 if p==41 else 1
            for a in range(1,10):
                m=mp*p**a
                if m>n:
                    break
                assert val(V[m],p)==val(24,p)
                assert (h[d+m]-L*scale*V[m])%p**a==0
            # Stronger all-coefficients mod p when p>d, p>=5.
            if p>d and p>=5:
                for i in range(n//p+1):
                    assert (h[d+p*i]-L*scale*V[i])%p==0
    print('All Fourier coefficients from -d to 256 and sampled prime-power tests OK')


def packed(a,b,p,n):
    """Product modulo p, packing to avoid quadratic Python loops."""
    size=1+((len(a)*(p-1)**2).bit_length()//8)
    def code(v):
        return int.from_bytes(b''.join(t.to_bytes(size,'little') for t in v),'little')
    y=code(a)*code(b)
    out=y.to_bytes(size*(len(a)+len(b)),'little')
    return [int.from_bytes(out[j:j+size],'little')%p for j in range(0,(n+1)*size,size)]


def pull(V,x,U,p):
    """Evaluate V(q)*U(x(q)) through len(U)-1 by direct substitution."""
    n=len(U)-1
    V=[v%p for v in V[:n+1]]
    x=[t%p for t in x[:n+1]]
    xp=V
    y=[0]*(n+1)
    for j,b in enumerate(U):
        if j>0:
            xp=packed(xp,x,p,n)
        if b:
            y=[(t+b*z)%p for t,z in zip(y,xp)]
    return y


def discrepancies():
    _,V,x=series(5*41)
    K,_=kernel(5*41)
    total=0
    hits=[]
    for p in (3,5,7,11,13,17,19,23,29,31,37,41):
        for m in range(1,p-1):
            U,_=U_series(m,K[:5*p+1],p)
            g=pull(V,x,U,p)
            ds=[(U[p*i]-U[i])%p for i in range(6)]
            dg=[(g[p*i]-g[i])%p for i in range(6)]
            assert dg==pull(V,x,ds,p)
            assert (not any(ds[:5]))==(not any(dg[:5]))
            total+=1
            if not any(ds[:3]):
                hits.append((p,m,ds[1:],dg[1:]))
    print('s=0 direct Hecke comparisons',total)
    print('p, m, first five discrepancies, transformed first five when first two vanish')
    for row in hits:
        print(*row)
    assert [(p,m) for p,m,*_ in hits]==[(3,1),(5,3),(7,1),(13,5)]


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    fourier()
    discrepancies()
