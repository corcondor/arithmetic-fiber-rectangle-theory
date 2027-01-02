"""Short initial strip for the depth raising theorem. No external packages."""
from collections import defaultdict
from math import comb
if not __debug__:
    raise RuntimeError("Please enable assertion checks.")

def strip(m):
    g=[0,1]
    for u in range(2,m+1):
        g.append(-u*sum(comb(u-2,j-1)*(j*(u-j)+2*(u-2*j)**2)*
                       g[j]*g[u-j] for j in range(1,u)))
    # h_{r,t} in the basis j^d d^i, scaled by 2^(1-r-t)
    H=[{(j,0):g[j]*j*j} for j in range(1,m+1)]
    for r in range(1,m+1):
        p=H[0]
        assert max(j for j,i in p)==r
        assert max(i for j,i in p)<=r-1
        assert [(i,v)for(j,i),v in p.items()if j==r]==[(0,r*r*g[r])]
        yield r,p
        new=[]
        for t in range(m-r):
            u=r+t+1
            h=defaultdict(int,H[t+1])
            for a in range(t+1):
                n,j=r+a,t-a+1
                k=g[j]*comb(t,a)
                lin=k*j*(u*u-j*j)
                const=2*k*n*(2*u*u-j*j)-2*lin
                for (i,b),v in H[a].items():
                    h[i,b]+=const*v
                    h[i,b+1]+=lin*v
            new.append({key:v for key,v in h.items() if v})
        H=new

def ev(p,d):
    return sum(v*j**d*d**i for (j,i),v in p.items())

def verify(m=9):
    for r,p in strip(m):
        D=2
        a=p[r,0]
        if r>=2:
            while ( (D+1)**(r-1)*(r-1)>=r*D**(r-1)
              or abs(a)*r**D<=sum(abs(v)*j**D*D**i for(j,i),v in p.items()if j<r)):
                D+=2
        assert D<=512
        vals=[ev(p,d)for d in range(2,D,2)]
        assert all(vals)
        sign=''.join('+' if v>0 else '-' for v in vals)
        print('depth',r,'dominance from',D,'tail sign', '+' if a>0 else '-',
              'first value',ev(p,2)*2**(r-1),'earlier signs',sign or 'empty')
        if r==3:assert ev(p,2)*4==1728

if __name__=='__main__':
    verify()
    print('All positive even excesses covered at depths 1 to 9.')
