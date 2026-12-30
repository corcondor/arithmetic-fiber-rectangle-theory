"""Exact checks for the all-order log coefficients and the interpolation.
Python 3.10+, standard library. Run with assertions enabled.
"""
from fractions import Fraction as Q
from math import comb, factorial
from functools import cache
from pathlib import Path
import sys

base=Path(__file__).resolve().parents[1]
if not (base/'sixteenth').is_dir():
    base=base.parent/'finite'
sys.path.insert(0,str(base/'sixteenth'))
from norms import direct

def mul(a,b,n):
    v=[0]*n
    for i,x in enumerate(a[:n]):
        if x:
            for j,y in enumerate(b[:n-i]):
                v[i+j]+=x*y
    return v

def apowers(W,K,k):
    a=[1]
    for i in range(1,k+1):
        a.append(-sum(a[j]*K[i+1-j] for j in range(i)))
    y=[1]
    for i in range(1,k+1):
        y.append(-sum(y[j]*W[i+1-j] for j in range(i)))
    h=mul([i*w for i,w in enumerate(W)][1:],[i*w for i,w in enumerate(W)][1:],k+1)
    F=mul(h,y,k+1)
    return a,[u+2*i*(i+1)*W[i+1] for i,u in enumerate(F)]

def walks(n,a,F):
    table={}
    def recur(v,c,b):
        i=v[-1]
        if len(v)==n:
            if i>1:return
            vkey=tuple(v.count(j) for j in range(max(v)+1))
            mult=Q(n,vkey[0])
            d,e=table.get(vkey,(0,0))
            table[vkey]=d+c*a[1-i]*mult,e+b*(a[1-i]-(F[1] if i==0 else 0))*mult
            return
        for j in range(max(0,i-1),n-len(v)+1):
            h=a[1+j-i]
            recur(v+[j],c*h,b*(h-(F[1+j] if i==0 else 0)))
    recur([0],1,1)
    return table

@cache
def harmonic(m,k):
    return sum((Q(1,j**k) for j in range(1,m+1)),Q(0))

def pieces(n,table,m):
    # Shifted power sums of the infinite trace, and a finite correction at j=1.
    c={}
    delta=0
    for h,(weight,special) in table.items():
        if not weight and not special:continue
        poles=[2*u+v for u,v in zip(h+(0,),(0,)+h)]
        tail=Q(1,2**n)
        for j,v in enumerate(h,1):
            tail*=Q(m-j,j*j*(1+j))**v
        delta+=(special-weight)*tail
        for d,t in enumerate(poles):
            f=[weight/2**n]
            for i,v in enumerate(h):
                p=m+d-i
                f=mul(f,[comb(v,l)*(-1)**l*p**(v-l) for l in range(min(t,v+1))],t)
            for i,v in enumerate(poles):
                if i!=d:
                    f=mul(f,[Q((-1)**l*comb(v+l-1,l),(i-d)**(v+l)) for l in range(t)],t)
            for l,y in enumerate(f):
                key=(d,t-l)
                c[key]=c.get(key,0)+y
    coeff=[Q(0)]*(2*n+1)
    coeff[0]+=delta
    for (d,k),v in c.items():
        coeff[0]-=v*harmonic(d,k)
        coeff[k]+=v
    assert coeff[1]==0
    assert coeff[-1]==Q(3*m,2)**n
    if n>=2:
        assert coeff[-2]==-Q(11*n,3)*Q(3,2)**n*m**(n-1)*(m+1)
    return coeff,c

def newton(L,n):
    p=[0]
    for j in range(1,n+1):
        x=j*L[j] if j<len(L) else 0
        x+=sum(L[i]*p[j-i] for i in range(1,min(len(L),j)))
        p.append(-Q(x,L[0]))
    return p

def interval(W,B,K,L):
    for m in range(2,len(L)):
        D=[[Q(1)]]
        for j in range(1,m):
            v=D[-1]+[Q(0)]
            w=Q(1)
            for i in range(j,0,-1):
                w*=Q(m-i,2*i*i*(i+1))
                l=j-i+1
                weight=(Q(2*B[l+1],l+2) if i==1 else K[l+1])*w
                for h,x in enumerate(D[max(0,i-2)]):
                    v[h+l]+=weight*x
            D.append(v)
        assert [x*L[m][0] for x in D[-1]]==L[m]

def main():
    if not __debug__:raise RuntimeError('assertions required')
    L,W,B,K=direct(34)
    interval(W,B,K,L)
    print('Interval determinants vs. deformed ODE, all coefficients through m=34: pass')
    a,F=apowers(W,K,10)
    for n in range(1,9):
        table=walks(n,a,F)
        for m in range(1,n+3):
            z,c=pieces(n,table,m)
            finite=z[0]+sum(y*harmonic(m-1+d,k) for (d,k),y in c.items())
            assert finite==newton(L[m],n)[n]
            if m==3 and n<=5:
                print('m=3, n=',n,'infinite coefficients [constant, zeta(2), ..., zeta(2n)]:')
                print(' '.join(map(str,z[:1]+z[2:])))
        print('n',n,'profiles',len(table),'Newton traces m=1..',n+2,'and top two coefficients: pass')

if __name__=='__main__':main()
