"""Verify without optimisation software. See README.md for mathematical inputs."""
import argparse,sys
from pathlib import Path
from math import comb,isqrt
if not __debug__:raise ValueError('Do not disable assertions.')
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
here=Path(__file__).resolve().parent
def prime(p):
    return p>=2 and all(p%i for i in range(2,isqrt(p)+1))
def table(path):
    return [tuple(map(int,l.split())) for l in path.read_text().splitlines() if l.strip()]
def base_rows(path):
    data={}
    for f in ('sixth/spectrum.txt','seventh/primes.txt','eighth/primes.txt'):
        for l in (path/f).read_text().splitlines():
            a,b=l.split('|')
            p,g,d,h,*u=map(int,a.split())
            W=set(map(int,b.split()))
            assert p not in data and d==p-(p+1)//3 and h%p
            data[p]=(set(u),W)
    assert sorted(data)==[i for i in range(5,10001) if prime(i)]
    assert all(data[p]==(set(),set()) for p in (167,193))
    return data
def lift(p,r,B,*values):
    assert 2<=B<p and len(values)==B and values[0]%p==0
    a=list(values)
    coefficients=[]
    for i in range(B):
        assert a[0]%p**i==0
        coefficients.append(a[0]//p)
        a=[y-x for x,y in zip(a,a[1:])]
    u=0
    for j in range(B-1):
        t=sum(v*comb(u,i) for i,v in enumerate(coefficients))
        assert t%p**j==0
        u-=((t//p**j)*pow(coefficients[1],-1,p)%p)*p**j
        u%=p**(j+1)
        assert sum(v*comb(u,i) for i,v in enumerate(coefficients))%p**(j+1)==0
    return r+p*u
def reduce_sources(path):
    src=base_rows(path)
    precise={}
    for f in ('eighth/digits.txt','eleventh/nodes.txt'):
        for p,r,B,*col in table(path/f):
            assert (p,r) not in precise
            precise[p,r]=(B,lift(p,r,B,*col))
    assert len(precise)==445
    T=[]
    seen=set()
    for p,r,k,c,b,d in table(path/'seventeenth/cells.txt'):
        assert (p,r) not in seen
        seen.add((p,r))
        if p in (13,19,509):
            assert (p,r) in {(13,5),(13,9),(19,8),(509,56)}
            continue
        assert (k==1 and r in src[p][0]-src[p][1]) or (k==2 and r in src[p][1]-src[p][0])
        if not b:
            assert c and (p,r) not in precise
            continue
        q0=(-c*pow(b,-1,p))%p
        rho=(r+p*(k-1+k*q0))%(p*p)
        B,w=precise.get((p,r),(2,rho))
        assert w%(p*p)==rho and (B==2 or k==1)
        T.append((p,r,k,B,w))
    assert seen=={(p,r) for p,(u,w) in src.items() if p>=11 for r in u|w}
    assert set(precise)<=seen
    return sorted(T)
def leg(a,p):
    s=pow(a,(p-1)//2,p)
    return s if s<2 else -1
def chi(a):
    return leg(a,167)*leg(a,193)
def signs(path):
    ps=[p for p in range(5,200001,2) if chi(p)==-1 and prime(p)]
    assert len(ps)==8973
    assert chi(2)==chi(3)==1
    assert [[leg(-i,q) for i in (1,2,3,4)] for q in (167,193)]==[[-1]*4,[1]*4]
    print('Inert primes from 5 to 200000:',len(ps))
    if path:
        rows=[x for f in ('fourteenth/residues.txt','fifteenth/signed.txt') for x in table(path/f) if chi(x[0])==-1]
        assert [(p,r) for p,r,_,_ in rows]==[(p,r) for p in ps for r in (1,2,3)]
        assert all(0<=u<p and (0<v<p if u==0 else v==-1) for p,r,u,v in rows)
        assert [x for x in rows if x[2]==0]==[(43,3,0,38)]
        print('Checked all stored first discrepancies and exceptional second digits:',len(rows))
def verify(which,T):
    f=here/f'proof{which}.txt'
    dat=list(map(int,f.read_text().split()))
    e,K,d,N,ell,*a=dat
    assert N==[1218,1224][e] and (K,d)==(20,28)
    assert e==which and len(a)==d+1 and a[-1] and 2<=ell<=1000
    assert all(sum(c*pow(y,i,ell) for i,c in enumerate(a))%ell for y in range(ell))
    from localnodes import data
    assert T==table(here/'nodes.dat')
    assert prime(14407)
    assert all(1<=r<=p-2 and k in (1,2) and 2<=B<p and w%p==r and 0<=w<p**B for p,r,k,B,w in T)
    nodes=data(e)
    Q=2**K  # m(m+1) is always even.
    tests=0
    for p,L in nodes.items():
        def score(h):
            return (d+1)*h-sum(h-j*B for B,w in L for j in range((h+B-1)//B))
        h=max(range(K+1),key=score)
        Q*=p**h
        coeff=[c%(p**h) for c in a]
        for B,w in L:
            for j in range((h+B-1)//B):
                mod=p**(h-j*B)
                assert sum((coeff[i]%mod)*comb(i,j)*pow(w,i-j,mod) for i in range(j,d+1))%mod==0,(p,w,j)
                tests+=1
    X=10**N
    bound=(X*(X+1))**K * sum(abs(c)*X**i for i,c in enumerate(a))
    assert 0<bound<Q
    print(f'parity={e}, exponent={N}, K={K}, degree={d}, no root mod {ell}, Taylor checks={tests}, digits(Q)={len(str(Q))}, digits(bound)={len(str(bound))}, floor(Q/bound)={Q//bound}')
    return N
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--source',type=Path,help='Path to pinned core/finite checkout')
    path=parser.parse_args().source
    signs(path)
    T=table(here/'nodes.dat')
    if path:
        assert reduce_sources(path)==T
        print('Local rows agree with the pinned input files.')
    assert len({(p,r) for p,r,*_ in T})==len(T)
    print('Candidate rows before parity filter:',len(T))
    print('Verified through 10^',min(verify(e,T) for e in (0,1)),sep='')
