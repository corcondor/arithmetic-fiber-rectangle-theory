"""Exact all-order spectral edge certificate for spectrum.md.
Python 3.10+, standard library. Run with assertions enabled.
"""
from spectrum import *

N=64
J=4
def evalpoly(f,x):
    y=0
    for a in reversed(f):
        y=y*x+a
    return y

def norm(f):
    return sum(map(abs,f))

def F(j):return 2*j*j*(j+1) if j else 1

def truncated(B,K):
    H=1
    D=[[[1]]+[[0] for _ in range(J)]]
    E=[1]
    for j in range(1,N+1):
        H*=F(j)
        v=[[F(j)*a for a in r]+[0] for r in D[-1]]
        e=F(j)*N*E[-1]
        w=[1]+[0]*J
        u=1
        for i in range(j,0,-1):
            for k in range(J,0,-1):w[k]-=i*w[k-1]
            u*=N+i
            l=j-i+1
            weight=2*B[l+1]//(l+2) if i==1 else K[l+1]*F(i-1)
            if i==1:assert not (2*B[l+1])%(l+2)
            t=max(0,i-2)
            e+=abs(weight)*u*E[t]*(N if i>1 else 1)
            for k in range(1+J):
                for b in range(k+1):
                    r=weight*w[k-b]
                    if r:
                        for j0,a in enumerate(D[t][b]):
                            v[k][j0+l]+=r*a
        E.append(e)
        D.append(v)
    return [[Q(x,H) for x in v] for v in D[-1]],Q(E[-1],N**N*H),[Q(x*F(N),H) for x in D[-2][0]]

if __name__=='__main__':
 L,W,B,K=direct(N+1)
 D,E,prev=truncated(B,K)
 q=[Q(1)]
 for j in range(1,8):
    q.append(-sum(x*D[0][j-i] for i,x in enumerate(q))-(Q(1432,1000) if j==1 else 0))
 assert q[0]==1 and min(q)>=0 and norm(q)<4 and E<9
 sup=E
 tot=0
 for k in range(J+1):
    sup-=norm(D[k])/N**k
    tot+=norm(mul(q,D[k],N+8)[2 if not k else 0:])/N**k
 err=tot+sup*norm(q)
 assert sup>0 and err<Q(3,20)
 print('Truncated determinant at N=64: absolute coefficient sum <9, multiplier norm <4')
 print('Rouche error through N=64 <3/20')
 # Intervals omitted. Long means length at least 33. For i>=33 the
 # order-one weight is explicit; each factor 1/j+1/N is below 1/20.
 long=2*864*34**2*Q(1,4)**29*Q(3,2)
 assert long<Q(1,10**10)
 starts=Q(3,2)*(Q(1,2*32**2)+Q(1,N*32))
 starts+=72*4*Q(1,3*32**3)*3*Q(1,20)**2*Q(10,9)
 assert starts+long<Q(1,500)
 assert err+4*9*Q(1,499)<Q(9,40)<Q(1432,1000)-1
 print('Uniform Rouche error on |z|=1, |h|<=1/64 <9/40')
 trq=newton(q,13)
 for n in range(1,14):
    assert Q(433,500)*Q(6,5)**(n-1)-trq[n]>1
 assert Q(433,500)*Q(6,5)**13>8
 assert max(Q(j,1)/Q(6,5)**(j-1) for j in range(1,8))<Q(5,2)
 assert Q(1432,1000)-Q(5,2)*Q(9,40)>Q(433,500)
 high=0
 for m in range(2,N):
    T=[Q(x,L[m][0]*m**i) for i,x in enumerate(L[m])]
    inv=[1]
    for j in range(1,10):
        inv.append(-sum(x*T[j-i] for i,x in enumerate(inv) if j-i<m))
    lam=inv[-1]/inv[-2]
    q=[1]+[inv[j]-lam*inv[j-1] for j in range(1,len(inv)-1)]
    err=norm(mul(q,T,N+12)[2:])
    assert min(q)>=0 and err<Q(3,1000)<lam-1
    assert lam>=Q(6,5) and min(newton(T,12)[1:])>1
    high=max(high,err)
 print('Direct uniform Rouche test m=2..63: multiplier error <3/1000')
 assert max(Q(j,1)/Q(119,100)**(j-1) for j in range(1,9))<3
 assert Q(119,100)**13>9
 print('All-order strict trace bounds: finite certificates pass')
 # At h=0 separate all intervals covering site N+1, including the singleton.
 sing=Q(3,2*(N+1)**2*(N+2))*Q(1,10000)
 pair=2*Q(33,4*N**6)
 larger=Q(72*36*12,33**9)*Q(10,9)
 bound=(sing+9*(pair+larger+long))*Q(500,499)
 assert bound<Q(1,50000000)
 a,b=Q(6984021,10**7),Q(6984023,10**7)
 for x,sign in [(a,1),(b,-1)]:
    assert abs(evalpoly(prev,x))<Q(1,10000)
    assert sign*evalpoly(D[0],x)>Q(4,10**8)
 print('0.6984021 < limiting dominant reciprocal < 0.6984023')
 assert Q(14318394,10000000)<1/b<1/a<Q(14318400,10000000)
 print('1.4318394 < limiting dominant eigenvalue ratio < 1.4318400')
