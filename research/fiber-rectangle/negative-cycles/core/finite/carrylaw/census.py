"""A dyadic census by balls, independent series samples and exact integers."""
from pathlib import Path
import sys
from collections import Counter
from math import prod, factorial, comb
from hashlib import sha256
from functools import lru_cache
from array import array
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'binaryresidue'))
from series import val, expansion, residue
from digits import jets
from checks import raw, Lambda


L=20
H=1<<L
B=62
MASK=(1<<B)-1
JETS=jets()
QMIN=lambda a:max(5,(7*a+11)//8)
NTEST=64


def jet(x):
    r=0
    for v in reversed(JETS[:72]):
        r=(r*x+v)&MASK
    return x-(x*x*(x+1)*r&MASK) & MASK


def setup():
    # Pairs with m in [1,H] and S(m) in [1,H/2] near a pole.
    # The only possible index at precision L is S(m) mod H.
    F=array('Q',[0])
    h=Counter()
    bounds=[0]*(NTEST+1)
    end=0
    for m in range(1,H+1):
        x=jet(m)
        F.append(x)
        a=x%H
        if 1<=a<=H//2:
            e=val(x-a)
            assert e<B
            end=max(end,e)
            if a<=NTEST:
                bounds[a]=e
            if 2*a<=m-1:
                h[e-L+1]+=1
    assert min(bounds[1:])>=L
    assert QMIN(NTEST+1)-end>4
    print("depths",H,"precision",B,"max denominator valuation",end)
    print("extra carries beyond bit",L,sorted(h.items()))
    print("small pole maximum",max(bounds))
    return F,bounds,end


def pole_bounds():
    # Verified lower bounds, sufficient for pruning. These are not used
    # as equalities to predict the answer on ambiguous balls.
    exact=set()
    q=[0]+[QMIN(a) for a in range(1,NTEST+1)]
    for a in range(1,17):
        x=a
        for k in range(43):
            x=(a+Lambda(x,JETS)//2) % (1<<78)
        assert val(x-Lambda(x,JETS)//2-a)>=78
        bits=22
        lam,t=expansion(x,bits)
        assert val(lam-Lambda(x,JETS))>=bits
        v=val(a*comb(x-1,2*a)*residue(t,2*a,1,x))
        assert v>=q[a]
        q[a]=max(q[a],min(bits,v))
        if v<bits:
            exact.add(a)
    print("residue lower bounds through a=16",*q[1:17])
    return q,exact


def proxies(m,x):
    r=m-1
    s=(2*x-m) & MASK
    u=s % H
    assert s+r<=MASK
    g=(r&u).bit_count()
    top=r+u
    k=r.bit_count()+u.bit_count()-(top%H).bit_count()-(top>>L)
    v=r.bit_count()+s.bit_count()-(s+r).bit_count()
    assert 0<=g<=k<=v<B-1
    return k,g,v


def shifted_ratio(N,r,j,base,P):
    # 2^base binom(N-j,r)/binom(N,r), computed without the long factorial.
    def ratios(A,start,stop):
        return prod(range(A+start,A+stop))
    if j>=0:
        a=ratios(N-r,1-j,1)
        b=ratios(N,1-j,1)
    else:
        a=ratios(N,1,1-j)
        b=ratios(N-r,1,1-j)
    a <<= base
    k=val(b)
    assert val(a)>=k
    return (a>>k)*pow(b>>k,-1,1<<P) % (1<<P)


@lru_cache(None)
def probe(m,x):
    # Compute v(c_m/B_m) directly at one positive representative.
    k,g,h=proxies(m,x)
    N=(2*x-1)&MASK
    N+=1<<B
    assert val((N+1)-2*m+Lambda(m,JETS))>=B
    for P in (max(12,h+3),max(18,h+7),max(24,h+13),B-L):
        assert P<=B-L
        lam,t=expansion(m,P)
        assert val(lam-Lambda(m,JETS))>=P
        z=sum(w*shifted_ratio(N,m-1,j,h,P) for j,w in t.items()) % (1<<P)
        if z:
            assert val(z)>=g
            return val(z)-h
    raise ArithmeticError(("insufficient sample precision",m,h))


def certify(F,bounds,end,q,exact):
    # Reduce F=U_D+sum rho_a/(S-a) on m+2^d Z_2 restricted to the sample.
    out=array('b',[-120])*(H+1)
    cover=Counter()
    cap=QMIN(NTEST+1)-end

    def visit(m,d):
        x=F[m]
        sep=d-2
        minima=[(0,True)]
        for a in range(1,NTEST+1):
            e=val(x-a)
            if e>=d:
                sep=min(sep,q[a]-bounds[a])
                if q[a]<=bounds[a]:
                    minima.append((q[a]-bounds[a],False))
            else:
                sep=min(sep,d+q[a]-2*e)
                if q[a]<=e:
                    minima.append((q[a]-e,a in exact))
        sep=min(sep,cap)
        minima.sort()
        if minima[0][1] and (len(minima)==1 or minima[0][0]<minima[1][0]):
            v=minima[0][0]
        elif sep<=0 and d<L:
            v=None
        else:
            v=probe(m,x)
            if v>=sep and d<L:
                v=None
        if v is None:
            visit(m,d+1)
            visit(m+(1<<d),d+1)
        else:
            out[m::1<<d]=array('b',[v])*(1<<(L-d))
            cover[d]+=1
    for m in range(1,17):
        visit(m,4)
    assert -120 not in out[1:]
    print("cover depth, balls",sorted(cover.items()))
    print("direct representatives",probe.cache_info().misses)
    print("error vector bytes",sha256(out[1:].tobytes()).hexdigest())
    return out


def information(F,error,D):
    # Prediction counts are exact. Entropies in bits are display values.
    from math import fsum, log2

    def score(k,extra):
        joint=Counter()
        for m in range(1,H+1):
            u=m&((1<<k)-1)
            if extra:
                u=(u<<8)+(error[m]+128)
            joint[(u<<8)+(D[m]+128)]+=1
        peak={}
        total=Counter()
        for w,n in joint.items():
            u=w>>8
            peak[u]=max(n,peak.get(u,0))
            total[u]+=n
        assert sum(total.values())==H
        entropy=fsum(n*log2(total[w>>8]/n) for w,n in joint.items())/H
        return sum(peak.values()),entropy

    print("k, P_k hits, optimal with k, optimal with k and E,"
          " H(D|k), H(D|k,E), I(D;k), I(D;E|k)")
    for k in (0,2,4,6,8,10,12,14,15):
        mask=(1<<k)-1
        p=[0]
        for u in range(1,mask+1):
            s=2*F[u]-u
            p.append((s&mask).bit_count()-((s+u-1)&mask).bit_count())
        # u=0 has s=0 and r=-1 in the low ring
        p[0]=-k
        hits=sum(p[m&mask]==D[m] for m in range(1,H+1))
        a,h=score(k,False)
        b,y=score(k,True)
        assert hits<=a<=b
        if k==0:
            base=h
        print(k,hits,a,b,*[f"{x:.7f}" for x in (h,y,base-h,h-y)])
    print("D=-v(m) hits",sum(D[m]==-val(m) for m in range(1,H+1)))
    print("check high-precision witness",715954,"vB",proxies(715954,F[715954])[2],
          "correction",error[715954],"D",D[715954])


def summarize(F,error):
    values=array('b',[0])
    sums=[0]*3
    cross=[[0]*3 for _ in range(3)]
    hist=Counter()
    for m in range(1,H+1):
        k,g,h=proxies(m,F[m])
        c=h+error[m]
        s=(m-1).bit_count()
        assert 0<=g<=c
        D=c-s
        values.append(D)
        hist[D]+=1
        Z=(c,g,s)
        for i,u in enumerate(Z):
            sums[i]+=u
            for j,w in enumerate(Z):
                cross[i][j]+=u*w
        if m>=128 and not m&(m-1):
            l=m.bit_length()-1
            means=[round(w/m,6) for w in sums]
            cov=[[(m*cross[i][j]-sums[i]*sums[j])/(m*m*l) for j in range(3)] for i in range(3)]
            print("ell",l,"means",*means,
                  "Var/ell c g D",*(round(cov[i][i],6) for i in (0,1)),
                  round(cov[0][0]+cov[2][2]-2*cov[0][2],6))
    print("error frequencies",sorted(Counter(error[1:]).items()))
    print("D histogram",sorted(hist.items()))
    print("exact covariance/ell c,g,s numerators (denominator H^2 ell)",
          *[[H*cross[i][j]-sums[i]*sums[j] for j in range(3)] for i in range(3)])
    for m,a in enumerate(raw(128),1):
        k,g,v=proxies(m,F[m])
        assert v+error[m]==val(a)-val(factorial(m-1))
        assert F[m]==(m-Lambda(m,JETS)//2)&MASK
    print("independent Lie recurrence m=1..128 OK")
    information(F,error,values)


def run():
    F,bounds,end=setup()
    q,exact=pole_bounds()
    e=certify(F,bounds,end,q,exact)
    summarize(F,e)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    run()
