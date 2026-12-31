"""Check low weights and the curvature test. Python 3.10+, assertions enabled."""
from fractions import Fraction as Q
from math import factorial
from diagonal import ode, coefficients, trace


def conv(x, y, n):
    v = [Q(0)]*(n+1)
    for i, a in enumerate(x[:n+1]):
        if a:
            for j, b in enumerate(y[:n+1-i]):
                v[i+j] += a*b
    return v


B,K = ode(46)


def red(x,p):
    return x.numerator*pow(x.denominator,-1,p)%p


def moments(m,N):
    # trace returns the centered trace after multiplying by z^(2n).
    tr=trace(m,N,N,K)
    P = [[Q(0)]*(N+1) for k in range(2*N+1)]
    P[0][0]=Q(3)
    for n in range(1,N+1):
        for k in range(1,2*n+1):
            P[k][n]=Q(k,n)*tr[n][2*n-k]
        assert not P[1][n] and P[2*n][n]==2*Q(3*m,2)**n
    assert P[2][1]==3*m and P[3][2]==-Q(99,4)*m*(m+1)
    for j in range(3,2*N+1):
        l=conv(P[2],P[j-2],N)
        r=conv(P[3],P[j-3],N)
        assert P[j]==[x/2+y/3 for x,y in zip(l,r)]
    return P


def recover(V2,V4,m):
    num=conv(V2[1:],V2[1:],m-1)
    den=[2*v for v in V4[2:]]
    r=[]
    for i in range(m):
        r.append((num[i]-sum(den[j]*r[i-j] for j in range(1,i+1)))/den[0])
    return r



def discrepancy(p,m,jmax):
    f=2*m*m*(m+1)
    g,u,q=[1],[0],[0]
    for i in range(1,p*jmax+1):
        u.append(sum(K[j]*g[i-j] for j in range(1,i+1))%p)
        q.append((i*u[i]+f*sum(u[j]*u[i-j] for j in range(1,i)))%p)
        qq=i*q[i]+f*sum(u[j]*q[i-j] for j in range(1,i))
        g.append((-2*((3*m*m+2*m)*u[i]-(3*m+1)*q[i]+qq))%p)
    return [(u[p*j]-u[j])%p for j in range(1,jmax+1)]


def test():
    for m in [1,2,3,5,6]:
        N=m+1
        r=coefficients(m,B,K)
        d=8**(m-1)*factorial(m-1)**2*factorial(m+1)//2
        P=moments(m,N)
        v2,v4=(conv(r,P[j],N) for j in (2,4))
        z=recover(v2,v4,m)
        assert z==r
        print("order",m,"recovered L(1)",d*sum(z),"from two columns")
    for p,m in [(5,3),(7,1),(7,2),(7,3),(7,4),(7,5),(11,6)]:
        P=moments(m,p-1)
        b=sum(red(P[3][n]/3-P[p+2][n],p) for n in range(1,p))%p
        delta=discrepancy(p,m,1)[0]
        assert (2*m*m*(m+1)*delta + 2*b)%p==0
        print("p",p,"r",m,"b",b,"delta_1",delta)


if __name__=="__main__":
    test()
