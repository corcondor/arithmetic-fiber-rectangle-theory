"""Exact finite word, BCH and trace checks. Numerical examples are marked."""
from math import comb, factorial
from fractions import Fraction as Q
from functools import cache

@cache
def cut(cuts,targets):
    if not cuts: return int(not targets)
    h=cuts[0]
    n=len(targets)
    ans=0
    for i,k in enumerate(targets):
        if k>h: continue
        w=comb(h,k)
        for side in (-1,1):
            j=i+side
            if j>=n or (j<0 and h!=k): continue
            L=list(targets)
            if j>=0:
                L[j]-=h-k
                if L[j]<0: continue
            del L[i]
            ans+=(-side)*w*(-1)**k*cut(cuts[1:],tuple(L))
    return ans

def test_words():
    count=0
    for a in (3,5,7,9):
        for b in (3,5,7,9,11):
            if a==b: continue
            d,e=a-1,b-1
            for m in range(2,8):
                ref=1-comb(e,d) if e>d else (1-comb(d,e))**(m-1)
                for k in range(m):
                    # target in reverse order from the MZV, k labels a after b
                    target=(d,)*k+(e,)+(d,)*(m-1-k)
                    val=sum((-1)**(m-1-s)*comb(m-1,s)*cut(
                        (d,)*s+(e,)+(d,)*(m-1-s),target) for s in range(m))
                    assert val==ref*(-1)**k*comb(m-1,k),(a,b,m,k,val,ref)
                    count+=1
    print(count,'MZV word pairings from deletion PASS')

def bernoulli(n):
    v=[Q(1)]
    for i in range(1,n+1):
        v.append(-sum(comb(i+1,j)*v[j] for j in range(i))/(i+1))
    return v

def logs(N,a,b,m):
    # Evaluate the product on words X^k, X^k Y.
    from itertools import combinations
    p=[Q(1)]+[Q(0)]*(m-1)
    r=[Q(0)]*m
    for j in range(N,0,-1):
        x,y=Q(1,j**a),Q(1,j**b)
        r=[r[k]+sum(p[k-i]*x**i*y/factorial(i+1) for i in range(k+1))
           for k in range(m)]
        p=[sum(p[k-i]*x**i/factorial(i) for i in range(k+1)) for k in range(m)]
    # log(1+Z) by decomposing X^(m-1)Y into nonempty subwords
    val=0
    for h in range(1,m+1):
        for L in combinations(range(1,m),h-1):
            q=Q((-1)**(h-1),h)
            t=0
            for k in L:
                q*=p[k-t]
                t=k
            val+=q*r[m-1-t]
    H=sum(Q(1,k**a) for k in range(1,N+1))
    B=bernoulli(m)
    total=Q(0)
    for j in range(1,N):
        u=sum(Q(1,k**a) for k in range(j+1,N+1))/H
        poly=sum(comb(m,k)*B[m-k]*u**k for k in range(1,m+1))
        total+=(Q(j+1)**(a-b)-Q(j)**(a-b))*poly
    assert H**m/factorial(m)*total == val
    assert val*(-1)**((m+1)//2)*(a-b)>0
    return val

def finite_pc():
    import sympy as s
    z=s.Symbol('z')
    for M in range(2,6):
        Z=s.prod((1-z/j**2)**(M+1-j) for j in range(1,M+1))
        D=s.prod(1-z/j**2 for j in range(1,M+1))
        slope=s.cancel(Z.diff(z)/Z-(M+1)*D.diff(z)/D-s.harmonic(M))
        t=s.series(slope,z,0,7).removeO()
        for k in range(2,8): assert t.coeff(z,k-1)==s.harmonic(M,2*k-1)
    print('Finite logarithmic derivative and odd harmonic sums PASS')

def demo():
    import mpmath as mp
    mp.mp.dps=35
    A=mp.zeta(3)
    for m in [2,3]:
        def term(j):
            u=mp.zeta(3,j+1)/A
            poly=(u*u-u if m==2 else u**3-mp.mpf('1.5')*u*u+u/2)
            return (1/(j+1)**2-1/j**2)*poly
        c=mp.nsum(term,[1,mp.inf])*A**m/mp.factorial(m)
        print('illustration only, C(3,5,%d)'%m,mp.nstr(c,16))
        if m==3: print('1728*C(3,5,3)',mp.nstr(1728*c,16))
    z=mp.mpf('0.25')
    v=mp.nsum(lambda k: z**k*mp.zeta(2*k-1)/k,[2,mp.inf])
    h=mp.exp(-(1+mp.euler)*z)/(mp.barnesg(1+mp.sqrt(z))*mp.barnesg(1-mp.sqrt(z)))
    assert abs(h-mp.exp(v))<mp.mpf('1e-30')
    print('Barnes ratio at z=1/4 (numerical)',mp.nstr(h,17))

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    test_words()
    for N in (2,4,7):
        for a,b in [(3,5),(5,3),(3,7),(7,9),(9,5)]:
            for m in range(2,11): logs(N,a,b,m)
    print('135 noncommutative log identities and signs PASS')
    finite_pc()
    demo()
