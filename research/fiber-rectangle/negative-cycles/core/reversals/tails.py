"""Check the two parameter tails by power series over Q and Q(sqrt(6)).
Original idea by Yuta Shibahara. Joint research by Yuta Shibahara and AI.
"""
if not __debug__:
    raise RuntimeError("Keep assertions enabled")

from fractions import Fraction as Q
from wells import levels, quotient, strong, table

def weak(E,m):
    # Ground-layer quotient. y(g) is the largest eigenvalue of g*A-D.
    R,diag,W=quotient(E)
    n=len(R)
    D=[v+38 for v in diag]
    i,k=[i for i in range(n) if not D[i]]
    r=dict(R[i])[k]
    assert r*dict(R[k])[i]==6 and len([j for j,v in R[i] if not D[j]])==1
    assert len([j for j,v in R[k] if not D[j]])==1
    # Each coefficient is a pair (x,y) for x+y*sqrt(6).
    v=[([Q(int(j==i)) for j in range(n)],[Q(int(j==k),r) for j in range(n)])]
    eig=[(Q(0),Q(0)),(Q(0),Q(1))]
    def component(j,d):
        a=sum(b*v[d-1][0][l] for l,b in R[j])
        b=sum(b*v[d-1][1][l] for l,b in R[j])
        for l in range(1,d+1):
            p,q=eig[l]
            u,t=v[d-l]
            a-=p*u[j]+6*q*t[j]
            b-=p*t[j]+q*u[j]
        return a,b
    for d in range(1,m):
        V,U=[Q(0)]*n,[Q(0)]*n
        for j in range(n):
            if D[j]:
                a,b=component(j,d)
                V[j],U[j]=a/D[j],b/D[j]
        v.append((V,U))
        # The residual on the two ground rows excludes y[d+1] and v[d,k].
        eig.append((Q(0),Q(0)))
        a,b=component(i,d+1)
        c,f=component(k,d+1)
        # r*v[d,k]+a+b*sqrt(6)=y[d+1].
        # -sqrt(6)*v[d,k]+c+f*sqrt(6)=sqrt(6)*y[d+1]/r.
        p,q=(a+r*f)/2,(b+r*c/6)/2
        eig[-1]=(p,q)
        V[k],U[k]=(p-a)/r,(q-b)/r
        assert component(i,d+1)==component(k,d+1)==(0,0)
    return eig

def tails():
    Es=[levels(table(s)) for s in (1,-1)]
    # g in (0,1/1024]. mu = y/g has |mu| < 4 on |g| <= 1/64.
    front=[weak(E,15) for E in Es]
    p=[(a-c,b-d) for (a,b),(c,d) in zip(*front)]
    assert p[:3]==[(0,0)]*3 and p[3]==(0,Q(41,115200))
    # Check y_+ - y_- and its derivative after division by g^3 and g^2.
    for der in (0,1):
        # |Delta mu_j| <= 8*64^j. Here j=k-1 for y_k.
        lead=Q(12,5)*p[3][1]*3**der
        err=sum((abs(a)+3*abs(b))*i**der*Q(1,1024)**(i-3)
                for i,(a,b) in enumerate(p) if i>=4)
        # omitted k>=16: consecutive bound ratio <=17/(16*16)<1/8
        err+=Q(8,7)*8*64**15*16**der*Q(1,1024)**13
        assert err < lead/2
    print("g<=1/1024: Delta y/g^3 and Delta M/g^2 positive, leading y",p[3][1],"* sqrt(6)")
    # x=1/g in (0,1/1024]. mu largest eigenvalue of A-xD.
    back=[strong(E,22) for E in Es]
    d=[a-b for a,b in zip(*back)]
    assert d[:7]==[0]*6+[Q(-63,4)]
    for magnet in (0,1):
        # Check Delta mu and Delta M=Delta(mu-x mu') after division by x^6.
        lead=abs(d[6])*(5 if magnet else 1)
        err=sum(abs(v)*(k-1)**magnet*Q(1,1024)**(k-6)
                for k,v in enumerate(d) if k>=7)
        err+=Q(8,7)*30*64**23*22**magnet*Q(1,1024)**17
        assert err<lead/2
    print("g>=1024: Delta mu/x^6 negative, Delta M/x^6 positive, leading mu",d[6])
if __name__=="__main__":
    tails()
