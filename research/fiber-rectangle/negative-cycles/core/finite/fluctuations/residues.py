"""Residues of the correction on three 5-adic discs.
Run next to the companion directory ternary, with assertions on.
"""
from pathlib import Path
import sys
root=Path(__file__).resolve().parents[1]/'ternary'
sys.path.insert(0,str(root))
from math import comb, factorial
import ternary as s

def bcoeff(tau,m,a,e,H):
    R,M=s.R,s.M
    q,u,d,bad,_=s.lift(tau,(m-tau)//5,e,a)
    assert not bad
    y=s.Q(u+m)
    c={}
    for i,x in enumerate(y.u.coeffs()):
        l=y.b+i+1
        if not x or not l:continue
        k=int(x);j=l
        while not j%5:
            assert k%5==0
            k//=5;j//=5
        c[l]=-k*pow(j,-1,M)%M
    c[0]=-sum(c.values())
    assert max(map(abs,c))<5**(e-H+1)
    assert 100*e<5**(e-H+1)
    assert all(x%5==0 for x in c.values())
    P=sum((R(v,j) for j,v in c.items()),R(0))
    P=R(s.F([int(x)//5 for x in P.u.coeffs()]),P.b)
    inv=R(1,-1)
    for i in range(e-1):inv+=R(1,-1)*(1-inv*a)
    E=R(0);B=R(1)
    i=0
    while 3*i<4*H:
        f=factorial(i);p=5**i
        while not f%5:f//=5;p//=5
        E+=B*(p*pow(f,-1,M))
        B*=P
        i+=1
    b=-(a.d()*inv).d()*q[2]*pow(int(q[2].u(1)),-1,M)*E
    return d,{j+b.b:int(x)%5**H for j,x in enumerate(b.u.coeffs()) if int(x)%5**H}

def binom(x,i):
    return comb(x,i) if x>=0 else (-1)**i*comb(i-1-x,i)
def numpos(d,b,i):
    return (-1)**(i-1)*i*sum(x*comb(k,i)*binom(d+k,k) for k,x in b.items()if k>=i)
def numneg(d,m,b,i):
    return (i+1)*sum((-1)**(-k-1-i)*x*comb(-k,i+1)*binom(d-m,-k)for k,x in b.items()if k<-i)

def check(e,H):
    s.ring(e)
    a=s.trajectory(e)
    def coeff(tau,m):
        d,b=bcoeff(tau,m,a,e,H)
        assert max(map(abs,b))<5**(e-H)
        return d,b
    M=5**H
    d,b=coeff(0,15)
    assert d==10
    A=numpos(10,b,5)%M
    B=numneg(10,15,b,10)%M
    c=(A*44*pow(3,-1,M)+B*44*pow(47,-1,M))%M
    assert A%25==5 and B%625==375 and c%25==15
    den=-15*comb(14,10)
    y=(-1)**15*sum(v*binom(d+i,15)for i,v in b.items())%M
    from direct import values
    v=values(15)[15]
    assert (A+B-den*y)%M==0 and y%125==83
    assert (v-y*factorial(14))%(M*25)==0
    print('precision',e,H,'at 15',A,B,c,'S',y)
    d,b=coeff(-2,-2)
    assert (d+5)%s.M==0
    A=numpos(-5,b,3)%M
    assert A%5==3
    print('at -2',A,A*pow(-3,-1,M)%M)
    # D(m)-m+4=0 is a contraction after moving m to the right.
    m=4
    for j in range(e):
        m=(4+s.lift(-1,(m+1)//5,e,a)[2])%s.M
    d,b=coeff(-1,m)
    assert (d-m+4)%s.M==0 and d>max(map(abs,b))
    A=numpos(m-4,b,4)%M
    assert A%625==375
    print('shifted',m,d,'A',A,'support',min(b),max(b))

# Rational partial fractions on a grid, with both signs.
def fractions_check():
    from fractions import Fraction as F
    for k in range(1,13):
        for m in range(-3,16):
            d=46
            p=q=x=y=F(1)
            for i in range(1,k+1):
                p*=F(d+i,d-m+i)
                q*=F(d-m-i+1,d-i+1)
                x+=F(numpos(m-i,{k:1},i),d-m+i)
                y+=F(numneg(i-1,m,{-k:1},i-1),d-i+1)
            assert p==x and q==y
    print('partial fractions 12 x 19 x 2')
if __name__=='__main__':
    fractions_check()
    check(10,5)
    check(14,8)
