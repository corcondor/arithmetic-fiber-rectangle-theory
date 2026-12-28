"""All checks use exact integers. Run after bip_counts.cpp.
Includes the two-connected planar bipartite family with adjustable limit."""
from collections import Counter
from itertools import permutations,product,combinations
from functools import lru_cache
from math import comb,prod
from pathlib import Path
from k4 import counts, V as vecs4, vectors
if not __debug__:raise RuntimeError("Enable assertions")

def orbit_type(p):
    seen=set();sizes=[]
    for i in range(len(p)):
        if i not in seen:
            r=0
            while i not in seen:
                r+=1;seen.add(i);i=p[i]
            sizes.append(r)
    return tuple(sorted(sizes))

def group(m):
    v=[(1,)+b for b in product((1,-1),repeat=m-1)]
    answer=set()
    for q in permutations(range(m)):
        for sig in v:
            def move(x):
                y=tuple(s*x[i] for s,i in zip(sig,q))
                return v.index(tuple(y[0]*r for r in y))
            answer.add(tuple(map(move,v)))
    assert len(answer) in (24,192)
    return answer

@lru_cache(None)
def burnside(m,top):
    """Number of classes for n>m via the cycle index of normalized column types."""
    ans=[0]*(top+1)
    data=Counter(orbit_type(p) for p in group(m))
    for rho,count in data.items():
        a=[1]+[0]*top
        for j in rho:
            for i in range(j,top+1):a[i]+=a[i-j]
        ans=[x+count*y for x,y in zip(ans,a)]
    g=sum(data.values())
    assert all(not x%g for x in ans)
    return [x//g for x in ans]

def inverse(n,t):
    r=[n+sum(a*b for a,b in zip(t,v)) for v in vecs4]
    assert min(r)>=0 and not any(x%4 for x in r)
    return tuple(x//4 for x in r)

def inner(x):
    a,b,c,d=x
    return a+b-c-d,a-b+c-d,a-b-c+d

def three(x):
    a,b,c=inner(x)
    n=sum(x);A=a*a+b*b+c*c;B=a*b*c
    return (3*n*n-A)//4,(n*(n-1)*(n-2)-B+A-2*n)//2

def real_counts(data):
    m0=Counter()
    for line in data.read_text().splitlines()[1:]:
        m,n,I,V,M,V1,D0=map(int,line.split())
        assert n>m
        m0[m]+=1
        assert I==burnside(m,400)[n]
        assert V1<=V<=I and V*M>=I>=2*V-V1 and I-V>=D0
        if m==4 and n<=20:assert len(vectors(n))==V
        if m==3 and n<=100:
            if n%2:assert D0==0
            if n<42:assert I-V==D0
            if n%2 and n<61:assert I==V
    print("Burnside checks by the original row actions:",dict(m0))
    for x,y in [((22,11,9,0),(21,15,4,2)),((33,17,11,0),(32,21,5,3))]:
        assert three(x)==three(y)
        print("K(3,n) nonzero product pair",sum(x),inner(x),inner(y),'vector',three(x))
    for n in range(100,3000,2):
        e=4 if n%4==0 else 2
        h=0
        while 2*e*e*5**(h+1)<=n*n:h+=1
        profiles=set();values=set()
        for a in range(h+1):
            x,y=e,0
            for u in range(h):
                j=1 if u<a else -1
                x,y=2*x-j*y,j*x+2*y
            S=inverse(n,(x,y,0))
            profiles.add(tuple(sorted(S)))
            values.add(three(S))
        assert len(profiles)==(h+2)//2 and len(values)==1
    print("powers of 2+i and 2-i for all even 100 <= n < 3000 OK")
    for n in range(4,120,4):
        m=n//4
        for x in range(m+1):
            for y in range(m+1):
                for z in range(m+1):
                    if x+y+z>m:continue
                    q=tuple(4*t for t in (x,y,z))
                    X=4*(m//2)
                    if max(map(abs,q))*3>min(X,n-X):continue
                    a=inverse(X,q);b=inverse(n-X,tuple(-r for r in q))
                    from k4 import moments
                    assert moments(a,b)==(2*sum(j*j for j in q),0,3*(2*X-n)**2)
    print("linear lower bound family for K(4,4m) OK")


def actual_columns(m):
    cols=[(1,)+v for v in product((1,-1),repeat=m-1)]
    def profile(flat):
        b=[0]*len(cols)
        for c in flat:
            b[cols.index(tuple(c[0]*x for x in c))]+=1
        return tuple(b)
    def obs(x):
        if m==4:
            a=tuple(x[cols.index((1,)+t)] for t in vecs4)
            b=tuple(x[cols.index((1,)+tuple(-u for u in t))] for t in vecs4)
            return counts(a,b)
        return three(x)
    return cols,profile,obs

def weak(n,s):
    if s==1:
        yield (n,)
    else:
        for i in range(n+1):
            for r in weak(n-i,s-1):yield (i,)+r

def squares(m):
    cols,profile,obs=actual_columns(m)
    actions=group(m)
    def least(x):return min(tuple(x[i] for i in p) for p in actions)
    seen={}
    for x in weak(m,len(cols)):
        b=[v for v,w in zip(cols,x) for _ in range(w)]
        t=profile(zip(*b))
        assert obs(x)==obs(t)
        w=min(least(x),least(t))
        assert seen.setdefault(w,obs(x))==obs(x)
    print("K(m,m)",m,"I,V,M",len(seen),len(set(seen.values())),max(Counter(seen.values()).values()))
    assert len(set(seen.values()))==len(seen)

def small_cases():
    for m in (3,4):squares(m)
    cols,profile,obs=actual_columns(4)
    actions=group(4)
    # Confirm all column actions are translations of the two tetrads with
    # independent translations and a common permutation of the three directions.
    rank={v:i for i,v in enumerate(vecs4)}
    def labels(v):
        y=v[1:]
        if y in rank:return 0,rank[y]
        return 1,rank[tuple(-x for x in y)]
    ids=[labels(v) for v in cols]
    proposed=set()
    for e,h,k in product(range(2),range(4),range(4)):
        for z in permutations([1,2,3]):
            r=(0,)+z
            proposed.add(tuple(ids.index((b^e,r[a]^(h if b==0 else k))) for b,a in ids))
    assert actions==proposed
    print('Full action on the two tetrads confirmed, order',len(actions))
    for n in range(5,16):
        seen=set();values={}
        for x in weak(n,len(cols)):
            if x in seen:continue
            seen.update(tuple(x[i] for i in p) for p in actions)
            values.setdefault(obs(x),[]).append(x)
        assert sum(map(len,values.values()))==burnside(4,400)[n]
        pair=next((v for v in values.values() if len(v)>1),None)
        assert bool(pair)==(n==5 or n>=8)
        if pair is not None:
            print("K(4,n) first pair by column profiles",n,*pair[:2],obs(pair[0]))
            assert obs(tuple(a+1 for a in pair[0]))==obs(tuple(a+1 for a in pair[1]))
    for n in range(4,64):
        from k4 import parts
        c={}
        for x in parts(n):c.setdefault(three(x),[]).append(x)
        pair=next((v for v in c.values() if len(v)>1),None)
        assert bool(pair)==(n>=(20,61,14,63)[n%4])
        if n in (14,20,61,63):
            print("K(3,n) seed pair",n,*pair[:2],three(pair[0]))

def chain(k,r,s):
    """Ring of r sets of 2k identical paths, then s pairs of unequal paths."""
    assert s>=4 and r>=1 and k>=1
    C=4*(r+2*s+1)
    return [(2*(s+i+1),)*(2*k) for i in range(r)]+[
        (C-2*j,C+2*j) for j in range(1,s+1)]

def nc(S,sig):
    """Count all cycles at the level of paths. No use of a polynomial formula."""
    f=Counter()
    for d,b in zip(S,sig):
        for i,j in combinations(range(len(d)),2):
            if b[i]!=b[j]:f[d[i]+d[j]]+=1
    for t in product(*(range(len(b)) for b in S)):
        if prod(b[i] for b,i in zip(sig,t))<0:
            f[sum(b[i] for b,i in zip(S,t))]+=1
    return tuple(sorted(f.items()))

def ringcheck(k,r,s):
    D=chain(k,r,s)
    switches=[t for t in product((1,-1),repeat=r+s) if prod(t)==1]
    sigs=list(map(lambda a:list(product((1,-1), repeat=len(a))), D))
    classes=set()
    for b in product(*sigs):
        def norm(t):
            return tuple(tuple(sorted(t[i]*x for x in z)) if i<r else tuple(t[i]*x for x in z)
                         for i,z in enumerate(b))
        classes.add(min(map(norm,switches)))
    Y=Counter(nc(D,b) for b in classes)
    c=(k+1)**r-k**r
    assert len(classes)==2**s*(2*k**r+c)
    assert len(Y)==2**(s+1)*k**r+(s+1)*c
    assert max(Y.values())==comb(s,s//2)
    print('Ring k,r,s =',k,r,s,'I,V,M =',len(classes),len(Y),max(Y.values()))

if __name__=='__main__':
    real_counts(Path(__file__).resolve().parents[1]/"results"/"bip_counts.txt")
    small_cases()
    for k,r,s in [(1,1,4),(2,1,4),(1,2,4),(1,1,5)]:
        ringcheck(k,r,s)
    print("OK")
