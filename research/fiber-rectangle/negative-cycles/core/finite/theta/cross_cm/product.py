"""Verify the collapsed Borcherds product and its CM valuations.
Uses the standard library and check.py. Run with assertions enabled."""
from math import comb
from check import make,calc
if not __debug__:raise ValueError('Keep assertions enabled')
def mult(a,b,N):
    s=[0]*(N+1)
    for j,v in enumerate(a):
        if not v:continue
        for k in range(N+1-j):s[j+k]+=v*b[k]
    return s
def moonshine(B):
    # q j(q) = E4^3 / prod(1-q^k)^24
    J=[1]+[0]*B
    for k in range(1,B+1):
        for n in range(k,B+1,k):J[n]+=240*k**3
    J=mult(mult(J,J,B),J,B)
    for k in range(1,B+1):
        for m in range(B,k-1,-1):
            J[m]+=sum(comb(23+i,i)*J[m-k*i] for i in range(1,m//k+1))
    assert J[:5]==[1,744,196884,21493760,864299970]
    return J
def denominator(N):
    B=max(N,N*N//12+1)
    J=moonshine(B)
    exponents=[0]*(N+1)
    exponents[2]=1
    for m in range(1,N//3+1):
        for n in range(1,N-3*m+1):
            exponents[3*m+n]+=J[1+m*n]
    P=[1]+[0]*N
    for k,e in enumerate(exponents):
        if not e:continue
        for j in range(N,k-1,-1):
            P[j]+=sum((-1)**i*comb(e,i)*P[j-k*i] for i in range(1,j//k+1))
    rhs=[(J[j//3] if j%3==0 else 0)-(J[j-2] if j>=2 else 0) for j in range(N+1)]
    assert P==rhs
    print('Borcherds identity verified in Z[[z]] through degree',N)
def val(a,p):
    assert a>0
    k=0
    while a%p==0:a//=p;k+=1
    return k
if __name__=='__main__':
    denominator(60)
    A=36946000
    B=565760
    d1=52250000**2-4*12167000000
    d2=1264000**2+4*681472000
    assert d1==2*A*A and d2==5*B*B
    assert A==2**4*5**3*7**2*13*29 and B==2**9*5*13*17
    print('Discriminants',d1,d2)
    vals=[]
    for s in (1,-1):
        *_,n1,n2=calc(make(s))
        row=[n1*val(d1,p)+n2*val(d2,p) for p in (29,17)]
        assert row==[2*n1,2*n2]
        print(s,'v29,v17',row)
        vals.append(row)
    assert 2*(vals[0][0]-vals[1][0])==48
    print('PASS')
