"""Exact Fourier, carry and covariance tests. No external packages."""
from fractions import Fraction as Q
from itertools import product
from math import comb
from census import jet, L, JETS
from series import val

def arrays(bits):
    n=1<<bits
    mask=n-1
    s=[(2*jet(m)-m)&mask for m in range(n)]
    assert sorted(s)==list(range(n))
    assert sorted((u+x-1)&mask for x,u in enumerate(s))==[i|1 for i in range(n)]
    return s

def exact_carries(bits):
    s=arrays(bits)
    n=1<<bits
    for m in range(n):
        r=(m-1)%(1<<bits)
        u=s[m]
        h=(r+u).bit_length()
        k=sum((r%(1<<j))+(u%(1<<j))>=1<<j for j in range(1,bits+1))
        assert k==r.bit_count()+u.bit_count()-(r+u).bit_count()
        assert k>=((r&u).bit_count())
        assert k==val(comb(r+u,r))
        assert h<=bits+1
    print("Kummer, joint digits and the two uniform grids",n,"OK")

def matrices(bits):
    # Simultaneous counts and raw moment sums in the two carry states.
    zero=lambda:[0]*3
    mat=lambda:[zero() for _ in range(3)]
    cnt=[1,0]
    sm=[zero(),zero()]
    sq=[mat(),mat()]
    for ell in range(1,bits+1):
        v=[0,0]
        t=[zero(),zero()]
        w=[mat(),mat()]
        for x,a,b in product((0,1),repeat=3):
            y=(x+a+b)//2
            h=(y,a*b,a)
            v[y]+=cnt[x]
            for i,s in enumerate(h):
                t[y][i]+=sm[x][i]+s*cnt[x]
                for j,r in enumerate(h):
                    w[y][i][j]+=(sq[x][i][j]+r*sm[x][i]+s*sm[x][j]
                                 +s*r*cnt[x])
        cnt,sm,sq=v,t,w
        if ell<=7:
            z=[0,0]
            f=[zero(),zero()]
            g=[mat(),mat()]
            for a in range(1<<ell):
                for b in range(1<<ell):
                    carry=(a+b)>>ell
                    z[carry]+=1
                    h=(val(comb(a+b,a)),(a&b).bit_count(),a.bit_count())
                    for i,r in enumerate(h):
                        f[carry][i]+=r
                        for j,s in enumerate(h):
                            g[carry][i][j]+=r*s
            assert (cnt,sm,sq)==(z,f,g)
        den=4**ell
        assert sum(cnt)==den
        means=[Q(a+b,den) for a,b in zip(*sm)]
        assert means==[Q(ell-1,2)+Q(1,2**(ell+1)),Q(ell,4),Q(ell,2)]
        cov=[[Q(w[0][i][j]+w[1][i][j],den)-means[i]*means[j]
              for j in range(3)] for i in range(3)]
        if ell in (4,32,256,bits):
            print("pair model",ell,"16 times covariance per digit",
                  *[round(float(16*x/ell),6) for row in cov for x in row])
    assert all(abs(16*cov[i][j]/bits-h)<Q(1,32)
               for i,row in enumerate(stationary()) for j,h in enumerate(row))

def stationary():
    h=[((a+b+x)//2,a*b,a) for x,a,b in product((0,1),repeat=3)]
    s=[Q(sum(r),8) for r in zip(*h)]
    v=[[16*(Q(sum(r[i]*r[j] for r in h),8)-s[i]*s[j])*
        (1+int(i==0)+int(j==0)) for j in range(3)] for i in range(3)]
    assert v==[[12,4,4],[4,3,2],[4,2,4]]
    print("stationary Hessian times 16",*[int(x) for row in v for x in row])
    return v

def jets_test(bits):
    # f(X)=X^2(X+1) R_0(X)/4.
    assert all(c%4==0 for c in JETS)
    poly=[0,0]+[x//4 for x in JETS]
    f=poly+[0]
    for i,c in enumerate(poly):
        f[i+1]+=c
    assert [i for i,c in enumerate(f) if c&1]==[2,3]
    mask=(1<<bits)-1
    def at(P,m):
        ans=0
        for a in P[::-1]:
            ans=(ans*m+a)&mask
        return ans
    deriv=[a*i for i,a in enumerate(f)][1:]
    half=[a*comb(i,2) for i,a in enumerate(f)][2:]
    p=[at(deriv,m) for m in range(1<<bits)]
    h=[at(half,m) for m in range(1<<bits)]
    assert sorted(h)==list(range(mask+1))
    peaks=[]
    for l in range(1,bits+1):
        chart={}
        for i,x in enumerate(p[:1<<l]):
            chart.setdefault(x%(1<<l),set()).add(i%(1<<((l+1)//2)))
        peaks.append(max(map(len,chart.values())))
    print("maximum number of reduced classes per critical fiber",*peaks)
    assert max(peaks)<=2

def orthogonal(n):
    # An integral relation of primitive 2^n roots vanishes exactly when
    # the two halves of its multiplicity vector agree.
    H=1<<n
    s=arrays(n)
    active=0
    for a,b in product(range(20),repeat=2):
        if not (a|b)&1:
            continue
        w=[0]*H
        for m,y in enumerate(s):
            w[(a*(m-1)+b*y)%H]+=1
        killed=w[:H//2]==w[H//2:]
        if (a+b)%8 or not b&1:
            assert killed
        active+=not killed
    print("complete sums modulus",H,"300 primitive pairs, nonzero",active)

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    exact_carries(10)
    matrices(1024)
    jets_test(14)
    for n in (8,10,12,14):
        orthogonal(n)
    print("all moment checks passed")
