"""Check the exceptional branch at r=17 via a level-one Fourier coefficient."""
from functools import cache
from math import comb, factorial
from trace import lie, centered, packed

p=11
mod=p*p


def mul(a,b):
    return packed(a,b,mod,len(a)+len(b)-2)


def sub(a,b):
    assert len(a)==len(b)
    return [(x-y)%mod for x,y in zip(a,b)]


def grid(r):
    # Full interval recurrence, not just the leading coefficient.
    y=[(2*i-r)*pow(2,-1,mod)%mod for i in range(r+1)]
    v=[[comb(2*j,j)//(j+1)*pow(x,j+1,mod)%mod for j in range(r-1)] for x in y]
    @cache
    def Q(i,j):
        t=sub(v[i],v[j])
        return mul(t,t)

    @cache
    def G(i,j):
        if i+1==j:
            return [1]
        ans=[0]*(2*(j-i-1)*(r-2)+1)
        for t in range(i+1,j):
            a=mul(mul(G(i,t),G(t,j)),sub(Q(i,t),Q(t,j)))
            c=comb(j-i-2,t-i-1)
            assert len(a)==len(ans)
            ans=[(x+c*y)%mod for x,y in zip(ans,a)]
        return ans

    @cache
    def H(n,i,j):
        if n==1:
            return mul(G(i,j),mul(Q(i,j),Q(i,j)))
        ans=H(n-1,i,j)
        l=j-i-n
        for t in range(l+1):
            a=i+n-1+t
            b=j-(a-i)
            left=mul(mul(H(n-1,i,a),G(a,j)),sub(Q(a,j),Q(i,j)))
            right=mul(mul(G(i,b),H(n-1,b,j)),sub(Q(i,j),Q(i,b)))
            c=comb(l,t)
            assert len(ans)==len(left)==len(right)
            ans=[(x+c*(u+v))%mod for x,u,v in zip(ans,left,right)]
        return ans
    f=H(r,0,r)
    assert not any(f[:r-1]) and not any(f[r::2])
    K=((2*r+2)*(r-2)-(r-1)+(r-1)%2)//2
    return [(f[i] if i<len(f) else 0) for i in (r-1+2*j for j in range(K+1))]


def polynomial(b):
    K=len(b)-1
    d=(K+1)//3
    u=[0]*(K+1)
    for j,c in enumerate(b):
        t=c*pow(3,j,mod)%mod
        for i in range(j+1):
            u[K-j+i]+=(-1)**i*comb(j,i)*t
    m=pow(16,-1,mod)
    P=[[c]+[0]*d for c in (3,3*pow(2,-1,mod)%mod,9*pow(8,-1,mod)%mod)]
    while len(P)<=K+1:
        P.append([m*(24*P[-1][i]-9*P[-2][i]+(P[-3][i-1] if i else 0))%mod
                  for i in range(d+1)])
    return [sum(u[j]*(4*P[j+1][d-i]-P[j][d-i]) for j in range(K+1))
            *pow(3*pow(1728,i,mod),-1,mod)%mod for i in range(d+1)]


def extract(R,n):
    # q j = 1728 q E4^3 / (E4^3-E6^2), computed modulo 121
    d=len(R)-1
    N=n+d+1
    def conv(a,b):
        return packed(a,b,mod,N)
    def inverse(a):
        assert a[0]==1
        w=[1]
        for i in range(1,len(a)):
            w.append(-sum(x*y for x,y in zip(a[1:i+1],w[::-1]))%mod)
        return w
    E4=[1]+[0]*N
    E6=[1]+[0]*N
    for i in range(1,N+1):
        for j in range(i,N+1,i):
            E4[j]=(E4[j]+240*i**3)%mod
            E6[j]=(E6[j]-504*i**5)%mod
    A=conv(E4,E4)
    V=conv(A,inverse(E6))
    C=conv(A,E4)
    D=sub(C,conv(E6,E6))
    assert D[0]==0
    quot=inverse([t*pow(1728,-1,mod)%mod for t in D[1:]])
    J=conv(C,quot)
    u=V
    answer=0
    for i,c in enumerate(R):
        answer+=u[n+i]*c
        u=conv(u,J)
    return answer%mod,V[n]


def main():
    if not __debug__:
        raise SystemExit('Run without -O')
    for r in (5,6,7,8):
        b=[x.numerator*pow(x.denominator,-1,mod)%mod for x in centered(r)]
        assert b==grid(r)
    print('Full interval polynomials vs cyclic deletion modulo 121 at r=5..8 OK')
    r=17
    b=grid(r)
    R=polynomial(b)
    assert len(R)==88
    n=p**3
    h,v=extract(R,n)
    L=list(lie(r))[-1][1]
    assert (h-L*v)%mod==0 and h%11==0 and h!=0 and v%11!=0
    print('r, K, d, n, h_n, v_n, quotient, L_r (last four modulo 121)')
    print(r,len(b)-1,len(R)-1,n,h,v,h*pow(v,-1,mod)%mod,L%mod)
    f0=(h//p)*pow(v*18*4**16*(factorial(16)//p),-1,p)%p
    alpha=-f0*pow(5,-1,p)%p
    assert (f0,alpha)==(7,3)
    print('Interpolation constant from Fourier data, first digit using slope 5:',f0,alpha)


if __name__=='__main__':
    main()
