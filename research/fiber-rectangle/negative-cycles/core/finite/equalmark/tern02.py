"""Supplement to tern1.py. Reuse its exact Laurent arithmetic and initial fixed point."""
from math import comb
from tern1 import Laurent, MOD, W, K, D, d, x, dx, partial, digit, split, Ures, check, divz, invd, val, z

def Ulift(m):
    w=1+z
    U=z if m%3==0 else z+z**2
    d=w**3
    for j in range(1,7):
        p=3**j
        a,b,c=split(Ures(m,U),p)
        t=a+w*b+w*w*c
        def Q(t):return z*(D(D(t))-D(t)) if m%3==0 else z*(t+2*D(t)+D(D(t)))
        U+=p*digit(t+Q(t)+Q(Q(t)))
    check(Ures(m,U),0)
    return U

VV=W*partial(W)
beta=divz(W*W*partial(VV)-VV*VV*pow(2,-1,MOD))*invd
def g(m,U):
    f=2*m*m*(m+1)
    A=3*m*m+2*m
    C=3*m+1
    T=D(U)
    return 1-2*(A*U-C*(T+f*U*U)+D(T)+3*f*U*T+f*f*U**3)
def integral(R):
    H=Laurent(0);w=1+z
    for i,a in R.items():
        if i==-1:continue
        j=val(i+1)
        r=3**j
        assert a%r==0
        H+=(Laurent({i+1:1})-1)*(a//r*pow((i+1)//r,-1,MOD))
    return H
for j in range(2):
 for n in range(9):
    m=3*n-j
    U=Ulift(m)
    R=dx*invd*divz(U)
    assert all(val(c)>=val(i+1) for i,c in R.items() if i!=-1)
    assert all(val(c)>=val(i+1)+2 for i,c in R.items() if i!=-1 and val(i+1)>=4)
    f=2*m*m*(m+1); alpha=f*R[-1]//3-m
    E=beta*g(m,U)*dx*invd*(1+f*integral(R))
    b=9 if j==0 else 3
    Em=Laurent({i:v%(3*b) for i,v in E.items()})
    y=Em*d**6
    assert min(y)>=0

    # substitute w=1+z numerically

    r={k:sum(a*comb(i,k) for i,a in y.items())%(3*b) for k in range((-j)%3,max(y)+1,3)}
    r={k//3:v for k,v in r.items() if v}
    rr={k-6:sum(a*comb(i,k)*(-1)**(i-k) for i,a in r.items() if i>=k)%(3*b) for k in range(max(r,default=-1)+1)}
    expected={-1:-3*n} if j else {-3:-9,-2:3,-1:-3*(n+1),0:3*(n+3)}
    assert {k:v for k,v in rr.items() if v}=={k:v%(3*b) for k,v in expected.items() if v%(3*b)}
    print(m,alpha%81,{k:v for k,v in rr.items() if v})
print("All three ternary discs PASS")
