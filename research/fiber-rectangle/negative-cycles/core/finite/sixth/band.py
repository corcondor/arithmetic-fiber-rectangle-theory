"""Dyadic path check using exact residues of exponential generating series.

Run python -B band.py. Python 3.10+, standard library only.
"""
from math import comb
from pathlib import Path
import sys

def v(n):
    assert n>0
    return (n&-n).bit_length()-1

def precompute(N,k=12):
    # Work in the exponential-series ring modulo 2^K. Pairing equal terms
    # handles division by 2 in S=T^2/2 without losing a bit.
    K=k+18
    mask=(1<<K)-1
    T,S,tau=[0,1],[0,0],[0,0]
    b1,b2,b3=[0,1],[0,1],[0,1]
    row=[1,1]
    for n in range(2,N+2):
        row=[1]+[(x+y)&mask for x,y in zip(row,row[1:])]+[1]
        a=sum(row[i]*T[i]*T[n-i] for i in range(1,(n+1)//2))
        if n%2==0:
            assert row[n//2]%2==0
            # The half of the central coefficient must be exact modulo 2^K.
            a+=(comb(n,n//2)//2)*T[n//2]**2
        S.append(a&mask)
        T.append((sum(row[i]*S[i]*T[n-i+1] for i in range(2,n+1))
                  -sum(row[i]*T[i]*(n-i)*S[n-i+1] for i in range(1,n)))&mask)
        tau.append(sum(row[i]*S[i]*T[n-i] for i in range(2,n))&mask)
        for a,b in ((T,b1),(b1,b2),(b2,b3)):
            b.append(sum(row[i]*T[i]*a[n-i+1] for i in range(1,n+1))&mask)
        assert T[n]%8 == (1 if n%4 in (0,1) else 7)
        assert b3[-1]%2
        if n>=3:
            assert v(tau[n])<=K-k
            assert min(v(tau[n]),3)==min(v(n-2),3)
    return tau,b3,k

def test(n,data,details=False):
    # For target n, normalize w_i by the minimum valuation m_i of a path
    # reaching i. Every rescaled transition is then 2-integral.
    tau,b,k=data
    mod=1<<k
    mask=mod-1
    fac=[1]
    val=[0]+[v(i) for i in range(1,n+2)]
    for i in range(1,n+2):
        fac.append(fac[-1]*(i>>val[i])&mask)
    inv=[pow(x,-1,mod) for x in fac]
    pop=[i.bit_count() for i in range(n+2)]
    tv=[0]*3+[v(x) for x in tau[3:n+2]]
    odd=[a*(b0>>e)&mask for a,b0,e in zip(inv,tau,tv)]
    m=[0]*(n+1)
    w=[0]*n+[1]
    for i in range(n-1,0,-1):
        pad=1+val[i]-val[n-i]+pop[i-1]
        vals=[m[j]+pad+pop[j-i+2]-pop[j+1]+tv[j-i+2] for j in range(i+1,n+1)]
        a=m[i]=min(vals)
        y=sum((w[j]*fac[j+1]*odd[j-i+2])<<(x-a)
              for j,x in enumerate(vals,i+1) if x-a<k)
        w[i]=(y*(i>>val[i])*inv[i-1]*pow((n-i)>>val[n-i],-1,mod))&mask
    base=min(m[1:])
    residue=sum((a*b0)<<(h-base) for a,b0,h in zip(w[1:],b[1:],m[1:]) if h-base<k)&mask
    if details:return base,residue
    if not residue:return base,None
    return base,base+v(residue)

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Use assertions")
    data=precompute(800)
    for t in (1,2,3):
        B=1<<(2*t+2)
        targets=list(range(2*B+(1<<t),3*B,2<<t))
        results=[test(n,data)[1] for n in targets]
        print(t,targets,results)
        assert all(a==-1 for a in results)
