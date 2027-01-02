"""Triangle moments, 13-site identity and product-state derivatives.
All tests use integers or rational arithmetic.
Original idea by Yuta Shibahara. Joint research by Yuta Shibahara and AI.
"""
from collections import Counter
from math import factorial, prod, comb
from itertools import combinations,product
from flint import fmpq_poly as P, fmpq
if not __debug__:raise RuntimeError("Keep assertions enabled")

def counts(h,sign,anisotropic):
    cols=[c for c in product((-1,1),repeat=h) if prod(c)==sign]+[(-1,)*h]
    if anisotropic:
        c=(1,)*(h-1)+(-1,)
        cols.extend((c,tuple(-x for x in c)))
    n=h+len(cols)
    S=[[0 if i==j else -1 if max(i,j)<h else 1 if min(i,j)>=h else
        cols[max(i,j)-h][min(i,j)] for j in range(n)] for i in range(n)]
    H=[0]*n
    for i,j,k in combinations(range(n),3):
        if S[i][j]*S[j][k]*S[k][i]<0:
            H[i]+=1;H[j]+=1;H[k]+=1
    a=h//2
    d=a*(n-h+a-1)
    for i,c in enumerate(cols,h):
        r=sum(c)//2
        assert H[i]==d+r*(r+1)
    g=[sum(c[i]*sum(c) for c in cols) for i in range(h)]
    assert (len(set(g))!=1)==anisotropic
    return H,cols,S

def graph(h,anisotropic):
    A,c,S=counts(h,1,anisotropic)
    B,d,K=counts(h,-1,anisotropic)
    D=Counter(A)
    D.subtract(B)
    a=h//2
    s=a*(len(c)+a-1)
    expected={s+i*(i+1):(-1)**(a-i)*(comb(h,a-i)-
        (comb(h,a-i-1) if i<a else 0)) for i in range(a+1)}
    assert {j:w for j,w in D.items() if w}==expected
    for j in range(a+1):
        assert sum(k**j*w for k,w in D.items())==(factorial(h) if j==a else 0)
    print("h",h,"N",len(c),"histogram difference",sorted(expected.items()),
          "first unweighted power sum",factorial(h),
          "inequality",("strict" if anisotropic else "equality"))
    if h==4 and not anisotropic:
        bridge(A,B,c,d,S,K)

def bridge(A,B,c,d,S,K):
    t=P([0,1])
    f=t**3-4*t**2-41*t+68
    q=9-4*t-t*t
    Z=4*(t+1)**2+9*q*q-8*q+48
    V=[]
    for U,cols,H in [(S,c,A),(K,d,B)]:
        w=[t+1]*4+[q+sum(y) for y in cols]
        assert sum((z*z for z in w),P([]))==Z
        for i,row in enumerate(U):
            assert not ((sum((a*v for a,v in zip(row,w)),P([]))-t*w[i])%f)
        V.append((sum((z**4 for z in w),P([])),
                  sum((r*v**2 for r,v in zip(H,w)),P([]))))
    dQ=V[0][0]-V[1][0]
    dM=V[0][1]-V[1][1]
    assert dQ==384 and dM==96 and 9*dM**2==4*54*dQ
    assert not ((Z*(12591*t**2+981*t-823716)+144*395876)%f)
    print("Z^2 Delta Q = 384, Z Delta M = 96, C^2/Delta Q = 54")

def potential(g,a):
    # Invert s = w + g*w/sqrt(1-w^2) directly, without Lagrange inversion.
    h=2*a
    s=P([0,1])
    w=P([])
    for k in range(1,h,2):
        out=(1+g)*w-s
        for j in range(1,(k-1)//2+1):
            out+=g*fmpq(comb(2*j,j),4**j)*w**(2*j+1)
        w-=s**k*(out[k]/(1+g))
    direct=-factorial(h-1)*w[h-1]
    y=P([fmpq((-1)**j*comb(2*j,j),4**j) for j in range(a)])
    z=((g+y)**(h-1)).truncate(a)
    b=P([])
    for j in range(a):
        b+=s**j*((P([1])-z*b)[j]/z[0])
    val=g*factorial(h-2)*b[a-1]
    assert direct==val and (-1)**a*val>0
    if a==2:assert val==fmpq(3*g,(g+1)**4)
    if a==3:assert val==fmpq(-45*g*(g-1),(g+1)**7)

if __name__=="__main__":
    for h in [4,6,8]:
        for b in [False,True]:graph(h,b)
    for a in range(2,11):
        for g in [2**(2*a-1),2**(2*a-1)+1,3*2**(2*a-1)]:
            potential(g,a)
    print("product-state derivatives, rows 4 to 20, three integer fields each OK")
