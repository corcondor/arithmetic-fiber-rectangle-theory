"""Exact bounds on the large-order constant of the original nonlinear ODE."""
from fractions import Fraction as Q
from math import factorial
from decimal import Decimal, localcontext
from functools import reduce

def add(a,b):
    c=[0]*max(len(a),len(b))
    for i,x in enumerate(a): c[i]+=x
    for i,x in enumerate(b): c[i]+=x
    return c

def mul(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): r[i+j]+=x*y
    return r

def val(a,x):
    out=0
    for y in reversed(a):out=x*out+y
    return out

def t(n):
    return (n+1)*(2*n-1)

def D(n):
    return (n+1)*factorial(2*n)//2**n

def series(n):
    a=[1]; a2=[1]
    for m in range(1,n+1):
        v=sum(a[m-1-i]*a2[i]*t(i+1) for i in range(m))
        assert v%2==0
        a.append(v//2)
        a2.append(sum(a[m-i]*a[i] for i in range(m+1)))
    return a

def build(a,K,d):
    # Work modulo X^(d+2). The denominator of the residual is a unit at zero.
    def times(p,q):
        return mul(p,q)[:d+2]
    def product(ps):
        return reduce(times,ps,[1])
    T=[[2,1-4*i,2*i*i-i-1] for i in range(K)]
    h=product(T)
    G=h
    rows=[]
    blocks=[]
    for s in range(K):
        # Twice X^2 A_{n,s}.
        b=[0,0,0]
        for i in range(s+1):
            b=add(b,mul([a[i]*a[s-i]],add(mul([2],T[i]),[0,0,t(s+1)])))
        blocks.append(b)
        Z=[]
        for j,y in enumerate(G):
            v=y-(T[s][1]*Z[j-1] if j else 0)-(T[s][2]*Z[j-2] if j>=2 else 0)
            assert v%2==0
            Z.append(v//2)
        G=Z
        rows.append([0]*(2*s)+times(b,G))
    # jth column is residual for P(X)=X^j after multiplying by 2h.
    cols=[]
    for j in range(d+1):
        c=times([2],h)
        for s in range(K):
            if 2*s+j>d+1: break
            if j:
                for l in range(2*s+1,d+2-j):
                    rows[s][l]+=(s+1)*rows[s][l-1]
            c=add(c,[-w for w in rows[s][:d+2-j]])
        assert c[0]==0 and c[1]==-2*h[0]*j
        cols.append(([0]*j+c)[:d+2])
    w=cols[0]
    P=[Q(1)]
    for j in range(1,d+1):
        b=-Q(w[j+1],cols[j][j+1])
        P.append(b)
        w=add(w,mul([b],cols[j]))
    assert all(x==0 for x in w[:d+2])
    assert P[:3]==[1,Q(-3,2),Q(7,4)]
    return P,blocks

def bound(P,blocks,K,d,R):
    # Upper bound on the sum of absolute coefficients of the residual
    # weighted by R^m, divided by R^(d+2).
    assert 0<R<Q(1,K)
    q=[abs(c) for c in P]
    upper=val(q,R)
    denom=2
    for s in range(K):
        denom*=2*(1-abs(s-1)*R)*(1-(s+Q(1,2))*R)
        upper+=R**(2*s)*val([abs(c) for c in blocks[s]],R)*val(q,R/(1-(s+1)*R))/denom
    return upper/R**(d+2)

def fmt(y):
    with localcontext() as c:
        c.prec=16
        return str(Decimal(y.numerator)/Decimal(y.denominator))

def certificate(N=640,K=80,d=156):
    assert N>=2*K+1 and d==2*K-4 and K>=4
    a=series(N)
    assert a[20]<D(20) and a[:6]==[1,1,10,229,8894,516762]
    P,blocks=build(a,K,d)
    M=N+1
    x=Q(1,M)
    pmin=2-val([abs(y) for y in P],Q(1,M-K))
    assert pmin>Q(1,2)
    # r_n=c_n/P(1/n). Relative residual sum with initial r_n in (0,4).
    r=[Q(a[n],D(n))/val(P,Q(1,n)) for n in range(M-K,M)]
    normalized=bound(P,blocks,K,d,Q(3,4*K))
    remainder=Q(2*D(K),2**K)*(1+x)/(1-K*x)**(2*K)
    err=(4*normalized+remainder)/pmin/((d+1)*N**(d+1))
    lo,hi=min(r)-err,max(r)+err
    assert 1<lo<hi<2
    print('a[0:6]',*a[:6])
    print('a[20]',a[20],'D[20]',D(20))
    print('N K d',N,K,d)
    print('first coefficients of P',*P[:8])
    print('sum bound (approx)',fmt(err),'width (approx)',fmt(hi-lo))
    places=0
    while int(lo*10**(places+1))==int(hi*10**(places+1)):places+=1
    w=int(lo*10**places)
    print('proven common decimals',places)
    print('lower',str(w)[0]+'.'+str(w)[1:])
    print('upper',str(w+1)[0]+'.'+str(w+1)[1:])

if __name__=='__main__':
    if not __debug__: raise RuntimeError("Run without -O")
    certificate()
