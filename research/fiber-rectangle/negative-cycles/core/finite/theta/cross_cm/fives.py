"""Class field norms via certified complex balls and negative pentagons.
Python 3.10+, python-flint 0.9.0, with the local check.py."""
from flint import acb,arb,ctx
from math import gcd,isqrt
from check import make,combinations,permutations,prod,comb,Counter
if not __debug__:raise ValueError('Run without -O')
ctx.prec=512

def cm_norm(k):
    d=25-k*k
    # Form [a,2*b,c] with discriminant -4d. Include each reduced form once.
    forms=[(a,b,(b*b+d)//a) for a in range(1,isqrt((4*d)//3)+1)
           for b in range(-a,a+1) if -a<2*b<=a and (d+b*b)%a==0
           and (a*a<d+b*b or a*a==d+b*b and b>=0)
           and gcd(a,2*b,(b*b+d)//a)==1]
    j=lambda a,b:(acb(-b,arb(d).sqrt())/a).modular_j()
    js=[j(a,b)for a,b,c in forms]
    assert len(js)==(4 if k<=2 else 2)
    assert all(not a.overlaps(b) for a,b in combinations(js,2))
    hits=[i for i,x in enumerate(js) if x.overlaps(j(5,k))]
    assert len(hits)==1 and hits[0]>0 and forms[0]==(1,0,d)
    b=js.pop(hits[0]);a=js.pop(0)
    # The order-two element pairs the remaining classes uniquely.
    z=(a-b)**2
    if js:z*=(js[0]-js[1])**2
    u=z.unique_fmpz()
    assert u is not None and u>0
    print('k,discriminant,class number,norm',k,-4*d,len(forms),u)
    return int(u)

def five(s):
    G=make(s)
    A=[]
    for v in combinations(range(13),5):
        n=0
        for p in permutations(v[1:]):
            if p[0]>p[-1]:continue
            z=v[:1]+p
            if prod(G[i][j] for i,j in zip(z,z[1:]+z[:1]))<0:n+=1
        if n:A.append((sum(1<<x for x in v),n))
    t=Counter()
    for (x,y),(z,w) in combinations(A,2):t[(x&z).bit_count()]+=y*w
    t[5]=sum(comb(y,2)for x,y in A)
    S=sum(y for x,y in A)
    assert S==7260 and sum(t.values())==comb(S,2)
    print('sign,b5,n0 through n5:',s,S,[t[i] for i in range(6)])
    return t
def val(n,p):
    e=0
    while n%p==0:n//=p;e+=1
    return e
if __name__=='__main__':
    I=[cm_norm(k)for k in range(1,5)]
    W=[[val(u,p) for u in I]for p in (17,79,59,31)]
    assert W==[[4,0,0,0],[0,2,0,0],[0,0,2,0],[0,0,0,2]]
    print('valuations 17,79,59,31:',W)
    a=five(1);b=five(-1)
    dd=[a[i]-b[i] for i in range(6)]
    assert dd==[-864,1440,336,-1680,720,48]
    v=[sum(x*y for x,y in zip(dd[1:5],row)) for row in W]
    print('valuations of positive rational ratio:',v)
    assert v==[5760,672,-3360,1440]
    print('PASS')

