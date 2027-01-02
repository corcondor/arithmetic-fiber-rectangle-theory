"""Simultaneous four-discrepancy obstructions for paired shifts, Python 3.10+."""
from itertools import combinations
from math import prod
from direct_311 import here, prime, anchors
if not __debug__: raise ValueError('Enable assertions')
def leg(t,p):return {1:1,0:0,p-1:-1}[pow(t,(p-1)//2,p)]
def V(q,t):
    x=leg(t,q)
    assert x
    return int(x==-1)
def insert(B,x):
    while x and x.bit_length() in B:x^=B[x.bit_length()]
    if x:B[x.bit_length()]=x
    return bool(x)
F=[q for q in range(11,10001) if prime(q) and q not in (13,19,509)]+[14407]
assert prime(14407) and len(F)==1223
L,seeds=anchors()
Z=[{},{}]
for row in (here/'rows.txt').read_text().splitlines()[1:]:
    e,p,*v=map(int,row.split())
    assert 0 in v and p-1 in v and p not in Z[e]
    Z[e][p]=set(v)
bad={}
stable={}
for r in range(1,25):
    T=Z[r%2]
    bad[r]={p for p in seeds[r]|{p for p in range(2,r+2) if prime(p)}
            if p not in T or r%p in T[p]}
    assert 2 in bad[r] and 3 in bad[r]
    assert all(x in bad[r] for x in seeds[r] if r%x==0)
    stable[r]={q for q in F if q>r+1 and q not in bad[r]
               and all(leg(s-r,q)==leg(-r,q) for s in T[q])}
def equations(rows):
    Q=sorted(set.intersection(*(stable[r] for r in rows)))
    X=[-r for r in rows]+sorted(set.union(*(bad[r] for r in rows)))
    data=[(q,sum(V(q,p)<<i for i,p in enumerate(X))) for q in Q]
    return data,(1<<len(rows))-1
def tw(rows):return list(rows)+[r+12 for r in rows]
def solve(rows):
    data,goal=equations(tw(rows))
    B={};ker=[]
    def red(x,y):
        while x and x.bit_length() in B:
            v,z=B[x.bit_length()];x^=v;y^=z
        return x,y
    for i,(q,v) in enumerate(data):
        x,y=red(v,1<<i)
        if x:B[x.bit_length()]=(x,y)
        else:ker.append(y)
    x,y=red(goal,0)
    if x:return None
    return [q for q,v in data],len(B),y,ker
def signed(r):
    args=tw([r])
    Q=[q for q in F if q>max(args)+1 and q not in bad[r]|bad[r+12] and not set(args)&Z[r%2][q]]
    B={};b=0
    for i,q in enumerate(Q):
        def v(s):return V(q,s-r)|V(q,s-r-12)<<1
        b|=v(0)<<(2*i)
        for s in Z[r%2][q]:insert(B,(v(s)^v(0))<<(2*i))
    k=len(B)
    for j,s in enumerate(args):
        for l in bad[s]:insert(B,sum(V(q,l)<<(j+2*i) for i,q in enumerate(Q)))
    h=len(B)
    assert insert(B,b)
    return len(Q),k,h,2*len(Q)-h
def subsets(x,ks):
    if not ks:yield x
    else:
        yield from subsets(x,ks[1:])
        yield from subsets(x^ks[0],ks[1:])
def minimum(sol):
    qs,rank,x,ks=sol
    def expand(v):return tuple(q for i,q in enumerate(qs) if v>>i&1)
    assert len(ks)<=15
    return min((prod(expand(v)),expand(v)) for v in subsets(x,ks))
def cover(left,D):
    if not left:yield ();return
    r=min(left)
    for s in sorted(left-{r}):
        if (r,s) not in D:continue
        for t in cover(left-{r,s},D):yield (D[r,s]+((r,s),),)+t
def run():
    print('r | stable rank dimension | joint local_rank rank codimension')
    for r in range(1,13):
        qs,rank,x,ks=solve([r]);joint=signed(r)
        assert len(ks)>=70 and joint[-1]>=712
        print(r,len(qs),rank,len(ks),*joint)
    D={}
    for pair in combinations(range(1,13),2):
        sol=solve(pair)
        if sol:D[pair]=minimum(sol)
    assert len(D)==33
    assert all(not solve(t) for t in combinations(range(1,13),3))
    sols=list(cover(set(range(1,13)),D))
    print('33 feasible edges, no feasible triple, matchings:',len(sols))
    assert len(sols)==78
    best=min(sols,key=lambda t: sorted(t,reverse=True))
    for d,Q,rows in best:
        assert prod(Q)==d and d%4==3
        chi=lambda x:prod(leg(x,q) for q in Q)
        for r in tw(rows):
            assert set(Q)<=stable[r] and chi(-r)==-1
            assert all(chi(x)==1 for x in bad[r])
        print('rows, absolute discriminant, factors',sorted(tw(rows)),d,Q)
    assert max(t[0] for t in best)==3660560420477419903294919
    y=__import__('direct_311').original(83,13**5)
    assert y[83]==4*13**4
    print('13-adic exception: L_83 = 4*13^4 mod 13^5')
    print('PASS')
if __name__=='__main__':run()
