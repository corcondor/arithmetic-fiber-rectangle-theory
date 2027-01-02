"""Product-state bifurcation in the two 13-site signed Ising graphs.
Original idea by Yuta Shibahara. Joint research by Yuta Shibahara and AI."""
from fractions import Fraction as F
from itertools import product, permutations
from math import prod

def P(z):
    return z**3-4*z*z-41*z+68

def graph(sign):
    cols=[t for t in product((1,-1),repeat=4) if prod(t)==sign]+[(-1,)*4]
    q=[sum(t) for t in cols]
    h=[[0]*13 for _ in range(13)]
    for i in range(13):
        for j in range(i+1,13):
            h[i][j]=h[j][i]=1 if i>=4 else (-1 if j<4 else cols[j-4][i])
    return q,h

def verify(h):
    m=len(h)
    A=[[int(i==j) for j in range(m)] for i in range(m)]
    c=[1]
    traces=[0]
    for k in range(1,m+1):
        A=[[sum(x*y for x,y in zip(row,col)) for col in h] for row in A]
        traces.append(sum(A[i][i] for i in range(m)))
        b=-sum(c[k-i]*traces[i] for i in range(1,k+1))
        assert b%k==0
        c.append(b//k)
    for z in range(m+1):
        assert sum(t*z**(m-i) for i,t in enumerate(c))==P(z)*(z*z-9)**3*(z+1)**4
    n=0
    for i in range(m-5):
        for a,b,c,d,e in permutations(range(i+1,m),5):
            if a<e and h[i][a]*h[a][b]*h[b][c]*h[c][d]*h[d][e]*h[e][i]<0:n+=1
    return n

D=10**96
def digits(name,L,U,n=50):
    M=10**n
    l,h=int(L*M),int(U*M)+1
    def fmt(x):
        return str(x//M)+'.'+str(x%M).zfill(n)
    assert 0<L<=U and h-l==1
    print(name,'in',fmt(l),fmt(h))

# Clear the denominator 2(z-8)(z+1) of the proposed eigenvector.
# Every residual has degree at most three, so four integer tests suffice.
def verify_direction(q,h):
    for z in range(4):
        w=[(z-8)*(z+1)]*4+[c*(z-8)-4 for c in q]
        residual=[sum(a*b for a,b in zip(row,w))-z*d for row,d in zip(h,w)]
        assert residual==[-P(z)]*4+[0]*9
    print('all 13 polynomial eigenvector identities OK')

def bounds(q,L,U):
    def w(t,z):
        return (2/(z-8)-F(t,2))/(z+1)
    assert all(w(t,U)>0 for t in q)
    def powers(z,d):
        return F(4,2**d)+sum(w(t,z)**d for t in q)
    nlo,nhi=powers(U,2),powers(L,2)
    return nlo,nhi,powers(U,4)/nhi**2,powers(L,4)/nlo**2

def main():
    if not __debug__:raise RuntimeError('Assertions required')
    a,b=8*D,9*D
    for _ in range(330):
        m=(a+b)//2
        if P(F(m,D))<0:a=m
        else:b=m
    L,U=F(a,D),F(b,D)
    assert F(804,100)<L<U<F(805,100) and P(L)<0<P(U)
    digits('lambda',L,U)
    qs=[]
    results=[]
    counts=[]
    for s in (1,-1):
        q,h=graph(s)
        counts.append(verify(h))
        print('sign',s,'negative 6-cycles',counts[-1],'q',*q)
        verify_direction(q,h)
        qs.append(q)
        results.append(bounds(q,L,U))
        digits('Q',*results[-1][2:])
    assert counts==[50320,50272]
    assert [sum(t**k for t in qs[0])-sum(t**k for t in qs[1])
            for k in range(5)]==[0,0,0,0,8*(counts[0]-counts[1])]
    (n,m,x,y),(r,s,z,w)=results
    assert n==r and m==s and z<w<x<y
    digits('D',n,m)
    dlo,dhi=24/((U+1)**4*m*m),24/((L+1)**4*n*n)
    assert x-w<=dlo<=dhi<=y-z
    digits('Qplus-Qminus',dlo,dhi)
    digits('coefficient product energy difference',dlo/(2*U*y*w),dhi/(2*L*x*z))
    print('j_P',F(256*139**3,395876))
if __name__=='__main__': main()
