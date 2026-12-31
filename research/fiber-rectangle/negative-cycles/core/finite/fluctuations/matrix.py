"""Independent finite determinants, the digit identity and the covariance."""
from fractions import Fraction as Q
from math import factorial as fac
from pathlib import Path
import sys
root=Path(__file__).resolve().parents[1]/'ternary'
sys.path.insert(0,str(root))
from direct import values

def digits(x,p=5):
    assert x>=0
    return 0 if x==0 else x%p+digits(x//p,p)

def val(x):
    x=Q(x)
    assert x
    n,d=x.numerator,x.denominator
    k=0
    while n%5==0:n//=5;k+=1
    while d%5==0:d//=5;k-=1
    return k

def matrix(m):
    # Use ordinary lists for W/x, 1/(W/x), W', (x/W)^3 and F.
    w=[1]
    for k in range(1,m):
        w.append(sum((1-2*j)*w[k-j]*sum(w[l]*(j-l)*w[j-1-l]
                    for l in range(j)) for j in range(1,k+1)))
    def mul(a,b):
        return [sum(a[j]*b[i-j]for j in range(i+1))for i in range(m)]
    I=[1]
    for i in range(1,m):I.append(-sum(w[j]*I[i-j]for j in range(1,i+1)))
    z=[x*(i+1)for i,x in enumerate(w)]
    A=mul(mul(I,I),I)
    F=[x+2*i*z[i]for i,x in enumerate(mul(mul(z,z),I))]
    return [[Q((m-j)*((A[i+1-j]if i+1>=j else 0)-(F[i]if j==1 else 0)),
              2*(j+1)*j*j) for j in range(1,m)] for i in range(1,m)]
def det(A):
    n=len(A)
    D=1
    for i in range(n):
        j=next((k for k in range(i,n)if A[k][i]),None)
        if j is None:return 0
        if j!=i:
            A[j],A[i]=A[i],A[j];D=-D
        D*=A[i][i]
        for k in range(i+1,n):
            t=A[k][i]/A[i][i]
            A[k]=[x-t*y for x,y in zip(A[k],A[i])]
    return D

def run():
    assert matrix(3)==[[5,Q(1,24)],[Q(-195,2),Q(1,8)]]
    a=values(40)
    for m in range(2,41):
        L=4**(m-1)*a[m]
        S=Q(a[m],fac(m-1))
        C=matrix(m)
        d=det([[int(i==j)-x for j,x in enumerate(row)]for i,row in enumerate(C)])
        c0=8**(m-1)*fac(m-1)**2*fac(m+1)//2
        assert d*c0==L
        assert val(d)==3*val(S)-2*val(L)-val(m)-val(m+1)
        if m in [3,4,5,15,23,29,40]:
            print('m',m,'nu(S,L,det)',val(S),val(L),val(d))
    print('exact determinants through',m)
    for j in range(1,5):
        n=5**j
        for m in range(n):
            for x in range(n):
                c=sum(x%5**i<m%5**i for i in range(1,j+1))
                assert digits(m)+digits((x-m)%n)-digits(x)-int(x<m)==4*c
    print('borrow equation all pairs through four digits')
    v=[[1,1,-1],[0,1,-1],[3,1,-1]]
    A=[[Q(sum(x*y for x,y in zip(u,w)),8)for w in v]for u in v]
    assert A[0]==[Q(3,8),Q(1,4),Q(5,8)]
    assert A[1]==[Q(1,4),Q(1,4),Q(1,4)]
    assert A[2]==[Q(5,8),Q(1,4),Q(11,8)]
    for row in A:print('cov',*row)
if __name__=='__main__':run()
