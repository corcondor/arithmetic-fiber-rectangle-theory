"""Exact tests of the marked reflection and quotient, Python 3.10+."""
from fractions import Fraction as Q

def mul(a,b):
    return [sum(a[i]*b[n-i] for i in range(n+1)) for n in range(4)]

def derivative(a):
    return [a[1],2*a[2],3*a[3],0]

def W_from_force(k):
    # Solve u r'' = Q_k(a), a=ur, in s=u^-2.
    a=[1]
    for n in range(1,3):
        a.append(-n*(2*n-1)*a[n-1]-k*sum(a[i]*a[n-i] for i in range(1,n)))
    x=[0]+mul(a+[0],a+[0])[:3]
    v=[0]+[(2*n+1)*a[n] for n in range(3)]
    w=[0]*4
    xp=x
    for n in range(1,4):
        w[n]=v[n]
        v=[u-w[n]*y for u,y in zip(v,xp)]
        xp=mul(xp,x)
    assert not any(v)
    return w

def apply(k):
    w=W_from_force(k)
    assert w==[0,1,-1,13-3*k]
    B=w
    for _ in range(3):
        B=mul(w,derivative(B))
    # P acts to degree 3. The outer derivative requires degree 4.
    def P(g,n):
        p=[(i-n)*y for i,y in enumerate(g)]
        for i in range(1,4):
            for j in range(i+1,4):
                p[j]+=2*(j+1)*i*i*g[i]*sum(
                    w[a]*w[b]*w[j-i+2-a-b]
                    for a in range(1,4) for b in range(1,4)
                    if 1<=j-i+2-a-b<=3)
        return p
    v=P(B,1)
    u=P(v,2)
    return w[3],B[3],v[3],u[3],16*u[3]

def j(p,q):
    return 256*(p**2-3*q)**3/(q**2*(p**2-4*q))

def check(k,C):
    L=apply(k)[-1]
    def V(a):
        return (a-1)**2+2*k*(a-1)**3/3
    for n in range(-3,6):
        a=Q(n,4)
        assert (L-C)*(a-Q(1,2))**2==1920*(V(a)+V(1-a)-2*V(Q(1,2)))
        z=1+2*k*(a-1)
        assert 12*k*k*(V(a)-V(Q(1,2)))==z**3-3*z-(1-k)**3+3*(1-k)
    t=1-k
    assert L-C==3840*t
    d=t*t
    p,q=3*t,3*(d-1)
    P,J=-2*p,p*p-4*q
    for n in range(1,9):
        X=Q(n,3)
        Y2=X*(X**2+p*X+q)
        Z=X+p+q/X
        assert Y2*(1-q/X**2)**2==Z*(Z**2+P*Z+J)
    u,v=j(p,q),j(P,J)
    assert u-v==432*d*(8-5*d)*(25*d**2-45*d+36)/((4-d)**2*(1-d)**2)
    assert u==6912/((4-d)*(1-d)**2)
    assert u>=v and (u==v)==(k==1)==(L==C)==(u==1728)
    # m=(2*lambda-1)^2 and t carry the same absolute parameter.
    m=3*d/(4-d)
    assert 4*m/(3+m)==d
    assert L+apply(2-k)[-1]==2*C
    return L,u,v

def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    l,r=apply(Q(0)),apply(Q(2))
    print("endpoint jets",*l,"and",*r)
    C=Q(l[-1]+r[-1],2)
    assert C==1728
    print("k L j j_quotient")
    for i in range(1,256):
        k=Q(i,128)
        L,u,v=check(k,C)
        if i%32==0:
            print(k,L,u,v)
    print("checked 255 shapes, 2295 marked evaluations and 2040 quotient evaluations")

if __name__=="__main__":
    main()
