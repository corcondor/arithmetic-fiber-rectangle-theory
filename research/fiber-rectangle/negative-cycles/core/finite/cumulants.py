"""A second test, independent of the table DP. Standard library only.
Compute c_{p,N}/p! from l labelled positions, using a random l-subset of ranks.
The coefficient at each order is exact in Fraction mode.
"""
from decimal import Decimal as D, localcontext
from math import comb, factorial
from fractions import Fraction as Q
from finite_dp import PI, extrap

def series(N, order, number):
    assert N>=order and order%2==0
    zero,one=number(0),number(1)
    total=[zero]*(order+1)
    for l in range(1,order+1):
        # dp[r] is weighted by the chance that the first t ranks contain exactly
        # r of the l labels. Include the exponential factors through spacing t.
        dp=[[zero]*(order+1) for _ in range(l+1)]
        dp[0][0]=one
        for t in range(1,N):
            for r in range(min(t,l),max(0,l+t-N)-1,-1):
                same=(N-t+1-l+r)*one/(N-t+1)
                plus=(l-r+1)*one/(N-t+1)
                w=(N*r-t*l)*one/(t*(N-t))
                cur=dp[r]
                prev=dp[r-1] if r else [zero]*(order+1)
                tmp=zero
                for j in range(order+1):
                    tmp=cur[j]*same+prev[j]*plus+w*tmp
                    cur[j]=tmp
        for p in range(max(2,l),order+1):
            if p%2: continue
            total[p]+=(-1)**(l-1)*comb(p,l)*(dp[l][p]+dp[l-1][p])/l
    return total

def odd_zeta(k):
    # Euler transformation of eta(k). Truncation error <= 2^-200/(1-2^(1-k)).
    vals=[D(1)/i**k for i in range(1,201)]
    result=D(0)
    for i in range(200):
        result+=vals[0]/D(2**(i+1))
        vals=[a-b for a,b in zip(vals,vals[1:])]
    return result/(1-D(2)**(1-k))

def theory(a):
    # B(z) = tan(pi*z)/(pi*z), obtained from tan' = 1+tan^2
    b=[D(1)]
    for n in range(1,a+1):
        b.append(PI**2*sum(b[j]*b[n-1-j] for j in range(n))/(2*n+1))
    v=b[a]/2-b[a-1]-2*sum(j*odd_zeta(2*j+1)*b[a-1-j] for j in range(1,a))
    zeta=b[a-1]*PI**2/(2*(4**a-1))
    L=(-1)**a*4*zeta/factorial(a-1)
    K=(-1)**a*4*a*v/factorial(a-1)
    return zeta/a,v,L,K

def main():
    with localcontext() as ctx:
        ctx.prec=60
        assert abs(odd_zeta(3)-D('1.2020569031595942853997381615114499907649862923405'))<D('1e-48')
        for N in [9,17]:
            exact=series(N,8,Q)
            v=sum(Q(1,j*j) for j in range(1,N))
            assert exact[2]==v*N/(N-1)
            for x,y in zip(exact,series(N,8,D)):
                assert abs(D(x.numerator)/x.denominator-y)<D('1e-47')
            print('N',N,'exact', *[str(x) for x in exact[2::2]])
        data={a:{} for a in range(1,5)}
        constants={a:theory(a) for a in data}
        for a,(z,v,L,K) in constants.items():
            print(f'h={2*a} L={L:.18f}, b={v:.18f}, K={K:.18f}, mixed K={K+4*L*PI**2/6:.18f}')
        print('N    N*(c_{h,N}/h!-zeta(h)/a), h=2,4,6,8')
        for j in range(8,14):
            N=2**j+1
            got=series(N,8,D)
            for a in data:data[a][N]=N*(got[2*a]-constants[a][0])
            print(N,*[f'{m[N]:.14f}' for m in data.values()],flush=True)
        for a,m in data.items():
            v=constants[a][1]; ans=extrap(m)
            print(f'h={2*a} extrapolate {ans:.16f} error {ans-v:.3E}')
            assert abs(ans-v)<D('1e-7')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('run without -O')
    main()
