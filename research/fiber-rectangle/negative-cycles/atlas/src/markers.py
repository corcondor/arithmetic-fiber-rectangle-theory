"""Recover a signed complete graph outside a set of marked vertices.

All matrices are encoded by integers; a set bit denotes a negative sign.
There is no access to the original graph in 'invert', only to measured
cycle counts.  The separate polynomial implementation checks both layers.
"""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, permutations, product
from math import factorial, comb, perm
from random import Random
from cover import direct

if not __debug__:
    raise RuntimeError("run without -O")


def quotient(x, y):
    a,b=divmod(x,y)
    assert b==0,(x,y)
    return a


def walsh(v):
    v=v[:]
    h=1
    while h<len(v):
        for i in range(0,len(v),h*2):
            for j in range(i,i+h):
                a,b=v[j],v[j+h]
                v[j],v[j+h]=a+b,a-b
        h*=2
    return v


def edges(m,x,a,z):
    neg={(i,j) for i,j in combinations(range(m),2) if (z>>i ^ z>>j)&1}
    neg.update((i,m+j) for i in range(m) for j,u in enumerate(x) if u>>i&1)
    neg.update((m+i,m+j) for (i,j),v in a.items() if v<0)
    return neg


def cycles(n,neg):
    # Canonically rooted unoriented cycles. Independent oracle for small n.
    total=[0]*(n+1)
    for r in range(3,n+1):
        for t in combinations(range(n),r):
            for w in permutations(t[1:]):
                if w[0]>w[-1]:
                    continue
                p=t[:1]+w+t[:1]
                total[r]+=sum((min(i,j),max(i,j)) in neg for i,j in zip(p,p[1:]))%2
    return tuple(total[3:])


def measure(m,x,a,brute=False):
    n=m+len(x)
    values=[]
    for z in range(1<<(m-1)):
        neg=edges(m,x,a,z)
        y=direct(n,neg)
        if brute:
            assert y==cycles(n,neg)
        values.append(y)
    return values


def extract(m,n,values):
    length=1<<m
    assert len(values)*2==length
    Q,P=[0]*length,[0]*length
    Q[0]=1
    for d in range(1,m//2+1):
        c=(1<<(d-1))*factorial(d-1)
        for ell in (3*d,3*d+1):
            vals=[perm(n,ell)//(2*ell)-2*row[ell-3] if ell<=n else 0 for row in values]
            spec=walsh(vals+vals[::-1])
            for mask in range(1,length):
                if mask.bit_count()!=2*d:
                    continue
                q=quotient(spec[mask],length*c)
                if ell==3*d:
                    Q[mask]=q
                else:
                    P[mask]=q-d*(m-2*d)*Q[mask]
    return Q,P


def multiply(a,b):
    out=[0]*len(a)
    for v in range(len(a)):
        s=v
        while True:
            out[v]+=a[s]*b[v^s]
            if not s:
                break
            s=(s-1)&v
    return out


def polynomials(m,x,a):
    # Grow the product by one hidden vertex at a time.  For the second
    # polynomial use an independent sum of terms with two factors omitted.
    t=1<<m
    unit=[1]+[0]*(t-1)
    L=[]
    for row in x:
        u=[0]*t
        for j in range(m):
            u[1<<j]=1-2*(row>>j&1)
        L.append(u)
    Z=[]
    for u in L:
        v=[quotient(r,2) for r in multiply(u,u)]
        v[0]=1
        Z.append(v)
    Q=unit
    for v in Z:
        Q=multiply(Q,v)
    P=[0]*t
    for (i,j),sig in a.items():
        v=multiply(L[i],L[j])
        for h,W in enumerate(Z):
            if h!=i and h!=j:
                v=multiply(v,W)
        P=[a+sig*b for a,b in zip(P,v)]
    return Q,P


def invert(m,k,Q,P):
    # Euler derivative of log Q, and R=P/Q in the square-free ring.
    t=1<<m
    G,R,c,B=[0]*t,[0]*t,[0]*t,[0]*t
    assert Q[0]==1 and P[0]==0
    c[0]=k
    fac=factorial(m+1)
    for v in range(1,t):
        d,r=divmod(v.bit_count(),2)
        if r:
            assert Q[v]==P[v]==0
            continue
        G[v]=2*d*Q[v]
        R[v]=P[v]
        s=(v-1)&v
        while s:
            G[v]-=Q[s]*G[v^s]
            R[v]-=Q[s]*R[v^s]
            s=(s-1)&v
        c[v]=quotient(G[v]*(-2)**(d-1),factorial(2*d))
        B[v]=quotient(R[v]*(-2)**(d-1)*fac,factorial(2*d+1))
    assert multiply(Q,R)==P
    mark=[quotient(2*h,t) for h in walsh(c)]
    assert mark==mark[::-1] and min(mark)>=0 and sum(mark)==2*k
    rows=[v for v in range(t//2) for _ in range(mark[v])]
    return rows,[quotient(4*h,t) for h in walsh(B)]


def segment(m,a,b,y):
    if (a^y)&(b^y):
        return 0
    d,r=(a^b).bit_count(),(a^y).bit_count()
    return quotient(factorial(m+1),(d+1)*comb(d,r))


def weight(m,a,b,y):
    mask=(1<<m)-1
    return (segment(m,a,b,y)+segment(m,a^mask,b^mask,y)
            -segment(m,a^mask,b,y)-segment(m,a,b^mask,y))


def read_private(m,rows,observed,expected=None):
    signs={}
    for y,b in enumerate(observed):
        terms=[(i,j,weight(m,rows[i],rows[j],y))
               for i,j in combinations(range(len(rows)),2)]
        terms=[t for t in terms if t[2]]
        if expected is not None:
            assert b==sum(expected[i,j]*w for i,j,w in terms)
        if len(terms)==1:
            i,j,w=terms[0]
            val=quotient(b,w)
            assert abs(val)==1
            assert signs.setdefault((i,j),val)==val
    return signs


def test(m,x,a,brute=False):
    values=measure(m,x,a,brute)
    Q,P=extract(m,m+len(x),values)
    assert (Q,P)==polynomials(m,x,a)
    rows,b=invert(m,len(x),Q,P)
    mask=(1<<m)-1
    codes=sorted((min(u,u^mask),j,1 if u<mask-u else -1) for j,u in enumerate(x))
    assert rows==[c[0] for c in codes]
    expected={(i,j):u*v*a[min(r,s),max(r,s)]
              for i,(_,r,u) in enumerate(codes)
              for j,(_,s,v) in enumerate(codes) if i<j}
    out=read_private(m,rows,b,expected)
    assert all(out[t]==expected[t] for t in out)
    return len(out),len(values)


def solve_ordered(m,rows,observed):
    """Recover signs using only private coordinates after subtraction."""
    r=observed[:]
    pairs=sorted(combinations(range(len(rows)),2),
                 key=lambda p:-max((rows[p[0]]^rows[p[1]]).bit_count(),
                                    m-(rows[p[0]]^rows[p[1]]).bit_count()))
    a={}
    hidden=0
    for j,(s,t) in enumerate(pairs):
        for y in range(1<<(m-1)):
            w=weight(m,rows[s],rows[t],y)
            if w and not any(weight(m,rows[u],rows[v],y) for u,v in pairs[j+1:]):
                if any(weight(m,rows[u],rows[v],y) for u,v in pairs[:j]):
                    hidden+=1
                b=quotient(r[y],w)
                assert abs(b)==1
                a[s,t]=b
                r=[v-b*weight(m,rows[s],rows[t],z) for z,v in enumerate(r)]
                break
        else:
            return None,None
    assert not any(r)
    return a,hidden


def direct_tests(quick):
    rng=Random(93541)
    complete=Counter()
    for m,k in [(2,2),(3,2),(4,1)]+([] if quick else [(2,3),(3,3),(4,2)]):
        # Enumerate all normalized hidden rows and every hidden signing.
        pairs=list(combinations(range(k),2))
        num=0
        for x in product(range(1<<(m-1)),repeat=k):
            for v in product((-1,1),repeat=len(pairs)):
                restored,b=test(m,x,dict(zip(pairs,v)),num<3)
                num+=1
                complete["settings"]+=b
                complete["graphs"]+=1
                complete["all_read"]+=restored==len(pairs)
        print("enumerated",m,k,num,flush=True)
    for m,k in ([(4,3),(6,2)] if quick else [(4,3),(5,2),(5,3),(6,3),(6,4),(7,3)]):
        for run in range(2):
            x=[rng.randrange(1<<m) for _ in range(k)]
            a={key:rng.choice((-1,1)) for key in combinations(range(k),2)}
            num,b=test(m,x,a,m+k<=7)
            complete["settings"]+=b
            complete["graphs"]+=1
            complete["all_read"]+=num==len(a)
    print("direct",*sorted(complete.items()),flush=True)


def example(quick):
    for m,x in [(6,[15,17,29])]+([] if quick else [(7,[61,12,7,54])]):
        a={t:1 if j%2==0 else -1 for j,t in enumerate(combinations(range(len(x)),2))}
        cases=1 if quick or m==7 else 8
        for j in range(cases):
            if cases==8:
                a={t:1-2*((j>>s)&1) for s,t in enumerate(a)}
            assert test(m,x,a)==(len(a),1<<(m-1))
        hits={}
        for y in range(1<<(m-1)):
            v={p:weight(m,x[p[0]],x[p[1]],y) for p in a}
            nz=[t for t in a if v[t]]
            if len(nz)==1:
                hits.setdefault(nz[0],(y,v[nz[0]]))
        assert hits.keys()==a.keys()
        print("observed",m,x,"all hidden signs",cases,sorted(hits.items()),flush=True)
    # Exercise configurations where explicit elimination is necessary.
    rng=Random(20261228)
    trials=300 if quick else 2000
    for m,k in [(6,3)] if quick else [(6,3),(7,4),(8,5)]:
        for h in range(trials):
            rows=sorted(rng.sample(range(1<<(m-1)),k))
            signs={e:rng.choice((1,-1)) for e in combinations(range(k),2)}
            v=[sum(sig*weight(m,rows[a],rows[b],y) for (a,b),sig in signs.items())
               for y in range(1<<m)]
            if len(read_private(m,rows,v))==len(signs):
                continue
            q,nontrivial=solve_ordered(m,rows,v)
            if q is not None:
                assert q==signs and nontrivial
                Q,P=polynomials(m,rows,signs)
                x,z=invert(m,k,Q,P)
                assert x==rows and z==v
                if m==6:
                    assert extract(m,m+k,measure(m,rows,signs))==(Q,P)
                print("subtraction",m,rows,h+1,len(read_private(m,rows,v)),len(q),
                      nontrivial,flush=True)
                break
        else:
            raise ValueError("no subtraction instance")


def opposing(m,k,trials,seed):
    """Use longer intervals and insist on avoiding all remaining boxes."""
    rng=Random(seed)
    good=Counter()
    mask=(1<<m)-1
    half=(1<<(m-1))-1
    for it in range(trials):
        x=[rng.randrange(half+1) for _ in range(k)]
        if len(set(x))!=k:
            continue
        T=sorted(((max(d,m-d),i,j) for i,j in combinations(range(k),2)
                  for d in [(x[i]^x[j]).bit_count()]),reverse=True)
        # Check all still-active pairs. Equal length competitors count.
        options=[]
        for D,i,j in T:
            a,b=x[i],x[j]
            if (a^b).bit_count()<D:
                b^=mask
            free=a^b
            assert free.bit_count()==D
            es=[(u,v) for d,u,v in T if d<=D and (u,v)!=(i,j)]
            found=False
            for rep in range(24):
                y=a^(rng.getrandbits(m)&free)
                if y in (a,b):
                    continue
                if any((not ((x[u]^y)&(x[v]^y))) or
                       (not ((x[u]^y^mask)&(x[v]^y))) or
                       (not ((x[u]^y)&(x[v]^y^mask))) or
                       (not ((x[u]^y^mask)&(x[v]^y^mask))) for u,v in es):
                    continue
                assert weight(m,x[i],x[j],y)
                found=True
                break
            options.append(found)
        good["distinct_rows"]+=1
        good["full"]+=all(options)
        good["positions"]+=sum(options)
    print("random",m,k,trials,*sorted(good.items()),flush=True)


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("--quick",action="store_true")
    quick=ap.parse_args().quick
    direct_tests(quick)
    example(quick)
    if not quick:
        for m in (10,12,14,16,18,20,24,28,32):
            opposing(m,12,100,1400+m)
    print("PASS",flush=True)
