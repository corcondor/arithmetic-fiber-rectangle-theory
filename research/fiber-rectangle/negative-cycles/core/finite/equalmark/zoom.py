"""Exact certificate for the second 7-adic disk. Python 3.10+.
The extension to all depths is proved separately."""
from math import factorial, comb
from functools import cache
from weighted7 import P, x
if not __debug__:
    raise RuntimeError('Assertions required.')

def exact(a,b):
    q,r=divmod(a,b)
    assert not r
    return q

def values(N,u):
    """Values V_m(1+u) via the labelled Leibniz recurrence of weighted7,
    stripping 2 per commutator. The inner dimension is total depth n."""
    @cache
    def edge(i,j,r,s):
        c,d=i+r*u,j+s*u
        return (c*c*(c*(2*j-2)-d*(2*i-1)),
                d*d*(c*(2*j-1)-d*2*i)-(c+d)**2*(c*(2*j-2)-d*2*i))
    g,f=[0,1],[0,1]
    for n in range(2,N+1):
        g.append(sum(comb(n-2,i-1)*g[n-i]*edge(i,n-i,0,0)[0]*g[i] for i in range(1,n)))
        f.append(sum(comb(n-2,i-1)*g[n-i]*(edge(i,n-i,1,0)[0]+edge(n-i,i,0,1)[0])*f[i]
                     for i in range(1,n)))
    a=[n**4*g[n] for n in range(N+1)]
    b=[(n+u)**4*f[n] for n in range(N+1)]
    out=[None]
    for m in range(1,N+1):
        out.append((-1)**(m+1)*exact((1+u)*a[m]+b[m],(1+u)*(m+1+u)))
        for n in range(N,m,-1):
            for d in range(m,n):
                l=n-d
                c=comb(n-m-1,d-m)
                b[n]+=c*(b[d]*g[l]*edge(d,l,1,0)[1]+a[d]*f[l]*edge(d,l,0,1)[1])
                a[n]+=c*a[d]*g[l]*edge(d,l,0,0)[1]
    return out

def shifted(vals):
    coeff=[0]*len(vals)
    base=[1]
    while vals:
        j=len(base)-1
        a=exact(vals[0],factorial(j))
        for i,b in enumerate(base):
            coeff[i]+=b*a
        vals=[y-x for x,y in zip(vals,vals[1:])]
        base=[v-j*w for v,w in zip([0]+base,base+[0])]
    return coeff

def small(N):
    data=[values(N,7*i) for i in range((N-1)//7+2)]
    result={}
    for m in range(2,N+1):
        if m%7 not in (6,0,1):
            continue
        q=(m-1)//7
        # Omitted degrees are multiples of 7^(q+2) even after reduction
        # by the monic polynomial vanishing on the q+2 integer nodes.
        c=shifted([row[m] for row in data[:q+2]])
        step=7**(q+1)
        assert all(t%step==0 for t in c[1:])
        result[m]=(c[0],P([0]+[v//step for v in c[1:]]))
    return result

if __name__ == "__main__":
    data=small(98)
    def B(m):
        c,p=data[m]
        q=(m-1)//7
        return p+exact(c,7**q)*x
    print('m  B_m  B_(m+49)/B_m  ord  deg   (constant coefficient first, mod 7)')
    for r,base in zip((7,14,21,28,35,42,49,48,13,29),
                      ('03','052','0606','00254','042555','0335311','00145123',
                       '04000001','001','005542')):
        t=B(r)
        M=B(r+49).exact(t)
        assert t.code()==base and len(t)-1==(r-1)//7+1
        assert M.code()=={48:'04000001',13:'34000001',29:'15000001'}.get(r,'04000003')
        print(r,t.code(),M.code(),t.order(),len(t)-1)
