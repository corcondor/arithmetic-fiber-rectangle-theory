"""Seven-adic weighted profiles for two adjacent depths. Python 3.10+.
Finite checks only. The Cartier and block arguments are in adjacent7.md.
"""
from math import factorial as fac

if not __debug__:
    raise RuntimeError("Enable assertions.")


def local(N, t, mod=7):
    """The scalar recursions in the variable x, at t=0,-1, modulo 7 or 49."""
    W = [0,1]
    J = [0,1]
    for n in range(2,N+2):
        W.append(sum(W[i]*(1-2*(n-i))*J[n-i] for i in range(1,n))%mod)
        J.append(sum(i*W[i]*W[n+1-i] for i in range(1,n+1))%mod)
    W2 = [0,0] + [sum(W[j]*W[n-j] for j in range(1,n))%mod
                   for n in range(2,N+2)]
    K, beta = [0], [0]
    for n in range(1,N+1):
        K.append(sum(W2[n+2-j]*W[j] for j in range(1,n+1))%mod)
        beta.append(sum(W2[n+2-j]*j*J[j]-((mod+1)//2)*J[j]*J[n+1-j]
                        for j in range(1,n+1))%mod)
    U, G, BG, H = [0], [1], [0], [0]
    for n in range(1,N+1):
        U.append(sum(K[j]*G[n-j] for j in range(1,n+1))%mod)
        G.append(-2*((3*t*t+2*t)-(3*t+1)*n+n*n)*U[n]%mod)
        BG.append(sum(beta[j]*G[n-j] for j in range(1,n+1))%mod)
        # H = 3 D log(W/x)
        H.append((3*n*W[n+1]-sum(W[j+1]*H[n-j] for j in range(1,n)))%mod)
    R = [1]
    for n in range(1,N+1):
        R.append((H[n]-sum(W[j+1]*R[n-j] for j in range(1,n+1)))%mod)
    R[0] = 0
    H = R
    C = [(h+(4*t*t+2*t)*u)%mod for h,u in zip(H,U)]
    return BG,C,U


def code(p):
    return ''.join(map(str,p))


def profile(t):
    p = 49
    B,C,U = local(7*p,t)
    b,c,u = B[p+t::p],C[p::p],U[p::p]
    print("t",t,"B",code(b),"C",code(c),"U",code(u))
    y = [[1]+[0]*7]
    for j in range(1,8):
        y.append([0]+[sum(fac(j-1)//fac(j-i)*C[p*i]*y[j-i][d] for i in range(1,j+1))%7
                      for d in range(7)])
    assert code(y[7]) == "04000003"
    out = []
    for a in range(1,8):
        e = [1]
        for i in range(1,a):
            e.append(2*t*t*a*sum(U[p*j]*e[i-j] for j in range(1,i+1))*pow(i,-1,7)%7)
        g = [0]+[sum(e[j]*B[p*(i-j)+t] for j in range(i))%7 for i in range(1,a+1)]
        v = [sum(fac(a-1)//fac(i)*(3*t+1)*g[a-i]*y[i][j] for i in range(a))%7
             for j in range(a)]
        out.append(code(v))
    return out


def mul(a,b):
    g = [0]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        for j,v in enumerate(b):
            g[i+j] += u*v
    return [r%7 for r in g]


def gcd(a,b):
    while b:
        r = a[:]
        while len(r)>=len(b):
            c = r[-1]*pow(b[-1],-1,7)%7
            for i,x in enumerate(reversed(b)):
                r[-1-i] = (r[-1-i]-c*x)%7
            while r and not r[-1]:
                r.pop()
        a,b = b,r
    return a


if __name__ == '__main__':
    pos = profile(0)
    neg = profile(-1)
    assert pos == ["0","20","150","4550","62660","633150","0565040"]
    assert neg == ["4","65","651","0623","04532","041036","3000004"]
    print("a   positive side   shifted side")
    for i,(p,n) in enumerate(zip(pos,neg),1):
        print(i,p,n)
    # Remove all powers of z in the first-scale formula in zoom.md.
    g = mul([1,4,5,1,2,3],[4,0,0,0,0,0,3])
    f = [4,0,0,0,0,0,1]
    assert len(gcd(g,f)) == 1
    B,_,_ = local(98,0,49)
    assert B[49::49] == [28,23]
    for N,expected,poly in ((49,4,[0,0,1,4,5,1,2,3]), (98,5,[0,0,0]+g)):
        scaled = (-1)**(N+1)*fac(N-1)*(N+1)*B[N]
        constant,rem = divmod(scaled,7**(N//7))
        assert rem==0 and constant%7 == expected
        poly[0] = expected
        assert len(gcd(poly,f))==1
    print("small constants 4 5")
    print("first-scale gcd degree 0")
    print("PASS")
