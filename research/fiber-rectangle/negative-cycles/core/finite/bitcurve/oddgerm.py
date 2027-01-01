"""Produce and check a polar vector on the m=-1 branch."""
from blockjet import product, qsolve, mpz
import sys

if not __debug__:
    raise SystemExit('Enable assertions')


def v(x):
    assert x
    return (x&-x).bit_length()-1


def column(q,M,seed):
    e=[0,0]
    w=0
    for j in range(2,M+1):
        s=1+2*v(j-1)
        e.append(max(e[-1],s+e[-2]))
        w+=s
    B=max(e[-1],2*e[-1]-w+(M+3)//2)+2*M.bit_length()+5
    mask=(mpz(1)<<B)-1
    p=[0]*(M+1)
    z=[0]*(M+1)
    def fill(j):
        n=M-j
        if j<2:
            p[j]=mpz(j==seed)<<e[-1]
        else:
            u=2*(n+1)**2
            s=v(u)
            assert z[j]%(1<<s)==0
            p[j]=(-(z[j]>>s)*pow(u>>s,-1,mask+1))&mask
        if p[j]:
            assert v(p[j])>=e[n]
    def go(L,R):
        if R==L+1:
            fill(L)
            return
        A=(L+R+1)//2
        go(L,A)
        h=R-L-2
        if h>0:
            k=max(A,L+2)
            t=product(p[L:A],q[:h],k-L-2,R-k,mask)
            for j,c in enumerate(t):
                z[k+j]=(z[k+j]+c)&mask
        go(A,R)
    go(0,len(p))
    p.reverse()
    return p, (sum(x*y for x,y in zip(q,p[1:]))&mask)


def solve(q,M,bits):
    # The columns are only a search algorithm. Check the result directly.
    x,c=column(q,M,0)
    y,d=column(q,M,1)
    det=x[0]*d-y[0]*c
    w=v(det)
    mask=(mpz(1)<<bits)-1
    inv=pow(det>>w,-1,mask+1)
    return [(((d*i-c*j)>>w)*inv)&mask for i,j in zip(x,y)]


def check(q,p,bits):
    M=len(p)-1
    mask=(mpz(1)<<bits)-1
    assert p[0]==1
    assert all(not z or v(z)>=(j+1)//2 for j,z in enumerate(p))
    vals=product(q,p[::-1],0,M+1,mask)[::-1]
    assert vals[1]==0
    for j in range(2,M+3):
        assert ((vals[j] if j<=M else 0)+2*(j-1)**2*p[j-2])&mask==0
    h=product(p,p,0,M+1,mask)
    S=sum(x*y for x,y in zip(h,q))&mask
    J=(S-vals[0])&mask
    assert S%2==1 and J%2==0
    return int(((J*pow(S,-1,mask+1))&mask)>>1)


def minus(h):
    bits=h+1
    M=2*bits
    q=qsolve(M+1,2*bits)
    small=(mpz(1)<<bits)-1
    q=[w&small for w in q]
    p=solve(q,M,bits)
    return check(q,p,bits)


if __name__=='__main__':
    b=int(sys.argv[1]) if len(sys.argv)>1 else 4160
    print(hex(minus(b)))
