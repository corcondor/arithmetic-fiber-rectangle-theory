"""Integer recurrence and the Frobenius obstruction. Python 3.10+."""
from math import prod
from fractions import Fraction
if not __debug__: raise SystemExit("Enable assertions")

def seeds(N):
    w=[0,1]; v=[0,1]
    for n in range(2,N+1):
        w.append(sum((1-2*j)*w[n-j]*v[j] for j in range(1,n)))
        v.append(sum(j*w[j]*w[n+1-j] for j in range(1,n+1)))
    def op(F):
        return [0]+[sum(j*F[j]*w[n+1-j] for j in range(1,n+1)) for n in range(1,N+1)]
    sq=[0,0]+[sum(w[j]*w[n-j] for j in range(1,n)) for n in range(2,N+2)]
    K=[0]+[sum(w[j]*sq[n+2-j] for j in range(1,n+1)) for n in range(1,N+1)]
    return K,op(op(v))

def base_L(K,F):
    n=len(F)-1
    L=[0]
    a=F[:]
    for m in range(1,n+1):
        L.append(4**(m-1)*a[m])
        a=[0]*(m+1)+[(j-m)*a[j]+2*(j+1)*sum(i*i*a[i]*K[j-i] for i in range(m,j)) for j in range(m+1,n+1)]
    return L

def multipliers(p,K):
    k=[x%p for x in K[:p+1]]
    t=[]
    for r in range(p):
        h=[1]
        for j in range(1,p):
            s=sum((r+i)**2*h[i]*k[j-i] for i in range(j))
            h.append((-2*(r+j+1)*pow(j,-1,p)*s)%p)
        t.append((-2*(r+1)*sum((r+i)**2*h[i]*k[p-i] for i in range(p)))%p)
    assert t[0]==t[-1]==0
    return t

def circles(p,K):
    """Evaluate the one-winding cycle formula at every field element."""
    from itertools import combinations
    out=[0]*p
    for size in range(1,p-1):
        for S in combinations(range(1,p-1),size):
            a=1
            for i,j in zip(S,S[1:]+(S[0]+p,)):
                a=(a*2*i*i*(i+1)*K[j-i])%p
            if not a:
                continue
            other=[i for i in range(p) if i not in S]
            for j in S:
                out[j]=(out[j]+a*prod(j-i for i in other))%p
    return out


def main():
    P=[5,7,11,13,17,19,23,29,31]
    K,F=seeds(5*max(P))
    L=base_L(K,F)
    density=Fraction(1)
    mu={}
    for p in [3]+P:
        t=multipliers(p,K)
        mu[p]=t
        if p<=17:
            assert t==circles(p,K)
            print("one-winding cycle test",p,"OK")
        assert all((L[m+p]-4*t[m%p]*L[m])%p==0 for m in range(1,len(L)-p))
        bad0=[m for m in range(1,p+1) if L[m]%p==0]
        badq=[m for m in range(1,p) if t[m]==0]
        bad=[m for m in range(1,p+1) if L[p+m]%p==0]
        if p!=3:density*=Fraction(len(bad),p)
        print(p,'L_p',L[p]%p,'initial zero',bad0,'mu zeros among r>0',badq,'later zeros',bad)
        if p in (5,23):print('mu',t, 'L',[L[r]%p for r in range(p)])
    print(density, float(100-100*density))
    for b, rs in [(3,[3,21]),(4,[9,39]),(9,[207,305,1231]),(10,[49,975,2097])]:
        for r in rs:
            m=20*4**b+r*2**b
            rows={}
            for p in P:
                q,j=divmod(m,p)
                value=L[j]*pow(4*mu[p][j],q,p)%p if j else 0
                if value:rows[p]=value
            print('b',b,'r',r,'m',m,rows)
if __name__=='__main__':main()
