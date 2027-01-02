"""All-prime tests on top cut tensors of the ordered logarithms. See digits.md."""
from math import comb, gcd
from functools import cache
from math import inf,prod,lcm
from fractions import Fraction as F
from itertools import permutations
from collections import defaultdict
from valuation import bernoulli,normalized,clear
from chord import compositions

if not __debug__:raise RuntimeError('Please enable assertions.')
@cache
def primes(h):
    return tuple(k for k in range(2,h+1) if all(k%i for i in range(2,int(k**.5)+1)))

def first(a,b):
    """Content of the integral two-letter defect, a,b in weight notation."""
    x,y=sorted((a,b))
    d,e=x-1,y-1
    q=comb(e,d)-1
    for k in range(d+2,d+e,2):
        q=gcd(q,comb(k,d)-comb(k,e))
        if q==1:break
    return q

def exceptional(p,top):
    """Generate unordered pairs of weights with two-letter content divisible by p."""
    if p==2:
        y=7
        while y<=top:
            x=2
            while 3<=y-x:
                yield y-x,y
                x*=2
            y=2*y+1
        return
    Q=p
    prev=[1]
    while Q<=top*2:
        for i,A in enumerate(prev):
            for V in prev[i:]:
                if Q<=top and Q-A-V>=3:yield Q-A-V,Q
            if p==5 and Q-2*A<=top and Q-4*A>=3:yield Q-4*A,Q-2*A
        if 3*Q<=top:yield Q,3*Q
        prev.append(Q)
        Q*=p

def classify(top,verbose=True):
    fact={}
    for p in primes(top+2):
        for x,y in set(exceptional(p,top)):
            assert 3<=x<y<=top
            fact[x,y]=fact.get((x,y),1)*p
    c,e=0,0
    for b in range(5,top+1,2):
        for a in range(3,b,2):
            f=first(a,b)
            if f!=fact.get((a,b),1):
                print("mismatch",a,b,f,fact.get((a,b),1))
                e+=1
            c+=1
    if verbose:print("tested",c,"pairs up to",top,"exceptional",len(fact),"mismatches",e)
    assert not e


def power(u,p):
    while u%p==0:u//=p
    return u==1

def digit(n,p):
    sm=0
    while n:n,z=divmod(n,p);sm+=z
    return sm

def formula(a,b,p):
    if p==2:
        x,y=(a+1)//2,(b+1)//2
        if power(x,2):
            if y<x:return digit(x-1,2)-digit(y-1,2)-1
            return y//x-2 if y%x==0 else inf
    elif power(a,p):
        if b<a:return (digit(a-1,p)-digit(b-1,p))//2-1
        return (b//a-3)//2 if b%a==0 else inf
    elif p==5 and a<b and (b-a)%4==0 and power((b-a)//4,5) and power(b,5):
        return 1
    if tuple(sorted((a,b))) in ex(p,max(a,b)):return 0
    return inf

@cache
def ex(p,top):return set(exceptional(p,top))
def trans(d,v,p):

    t=(1-comb(d,v))%p
    if (comb(max(d,v),min(d,v))-1)%p:
        return None
    out=[]
    for k in range(2,d+v,2):
        if k in (d,v) or (comb(k,d)-comb(k,v))%p==0:
            continue
        u=d+v-k
        if (1-comb(d,u)-t)%p:
            return None
        out.append(u)
    return tuple(out)
def height(d,v,p,active=(),memo=None):
    if memo is None:memo={}
    if v in memo:return memo[v]
    E=trans(d,v,p)
    if v in active or E is None:return inf
    a=1+max([height(d,u,p,active+(v,),memo)for u in E]+[-1])
    memo[v]=min(a,inf)
    return memo[v]


def check(P,top):
    total=finite=0
    for p in P:
        for a in range(3,top+1,2):
            memo={}
            for b in range(3,top+1,2):
                if a==b:continue
                h=height(a-1,b-1,p,(),memo)
                assert h==formula(a,b,p),(a,b,p,h,formula(a,b,p))
                total+=1;finite+=h<inf
    print("graph vs digits",top,len(P),"primes",total,"tested",finite,"finite")

def occurs(a,b,p,n):
    if p>n+1:return False
    h=formula(a,b,p)
    if p==2:return n==1 or n%2==0 or h>0
    return n%(p-1)<=h

def nu(k,p):
    if k==0:return inf
    if isinstance(k,F):
        return nu(k.numerator,p)-nu(k.denominator,p)
    j=0
    while k%p==0:
        j+=1;k//=p
    return j

def costs(a,b,p,N,B):
    d,e=a-1,b-1
    # Build just the nodes reachable within N steps, with all nonzero
    # integer edges. The DP below may use additional rounds at these nodes.
    V={e};fresh=V;edges={}
    for _ in range(N+1):
        more=set()
        for v in fresh:
            K=comb(max(d,v),min(d,v))
            t=1-comb(d,v)
            E=[]
            for k in range(min(v,d)+2,v+d,2):
                if k==v or k==d:continue
                val=comb(k,d)-comb(k,v)
                if val:
                    u=d+v-k
                    more.add(u)
                    E.append([u,nu(val,p),nu(1-comb(d,u)-t,p),inf])
            edges[v]=(nu(K-1,p),E)
        fresh=more-V;V=V|fresh
        if not fresh:break
    f=dict.fromkeys(edges,0);M=[0]
    for j in range(1,N+1):
        g={}
        for v,(base,E) in edges.items():
            t=base if v>d else base*j
            for edge in E:
                u,c,z,last=edge
                edge[3]=min(f.get(u,inf),z+last)
                t=min(t,c+edge[3])
            g[v]=t
        M.append(g[e]);f=g
    assert M[1]==nu(first(a,b),p)
    t=1-comb(d,e)
    beta=[nu(sum(comb(l,k)*t**(l-k)*B[k] for k in range(l+1)),p)
          for l in range(N+1)]
    return [min(beta[l]+M[n-l] for l in range(n+1)) for n in range(N+1)]

@cache
def insert(a,q,t):
    # All placements, counted with multiplicity.
    if not q:return [t]
    if not t:return [(a,)*q]
    return [(a,)+w for w in insert(a,q-1,t)]+[
        t[:1]+w for w in insert(a,q,t[1:])]

def log_tensor(a,b,n):
    # Ordinary cut integrals via chord.py, then the logarithm directly.
    # Group equal adjacencies in neither algorithm here.
    z=defaultdict(F)
    for length in range(1,n+2):
        for parts in compositions(n+1,length):
            t=parts[-1]-1
            T=normalized((a,)*t+(b,))
            for q in parts[:-1]:
                assert normalized((a,)*q)=={(a,)*q:F(1)}
                z1=defaultdict(F)
                for key,c in T.items():
                    for u in insert(a,q,key):
                        z1[u]+=c
                T=z1
            for w,c in T.items():z[w]+=F((-1)**(length-1),length)*c
    return {w:c for w,c in z.items() if c}

def compare(pairs,pr):
    N=max(pairs.values())
    B=bernoulli(N)
    vals=tests=keys=0
    for (a,b),R in pairs.items():
        f={p:costs(a,b,p,R,B) for p in pr}
        for n in range(1,R+1):
            T=log_tensor(a,b,n)
            assert T
            alpha=lcm(*(c.denominator for c in T.values()))
            Z=prod(p for p in primes(n+1) if occurs(a,b,p,n))
            assert alpha==Z,(a,b,n,alpha,Z)
            keys+=len(T);tests+=1
            for p in pr:
                v=min(nu(c,p) for c in T.values())
                assert v==f[p][n],(a,b,n,p,v,f[p][n])
                if p==2:assert v==(-1 if n==1 or n%2==0 else nu(first(a,b),2)-1)
                vals+=1
        clear()
        normalized.cache_clear()
        insert.cache_clear()
    print("full tensors",tests,"nonzero entries",keys,"exact valuations",vals)

def main():
    classify(515)
    check([2,3,5,7,11,13,17,19,23,29,31,37,41,43,53,61],261)
    for p,ab in [(41,(41,1681)),(5,(21,25)),(5,(25,3)),
                 (3,(27,45)),(2,(31,9)),(2,(3,11)),(7,(49,343))]:
        a,b=ab
        h=height(a-1,b-1,p)
        assert h==formula(a,b,p)
        print("a,b,p,height",a,b,p,h)
    print("41,1681 prime 41 through depth 121","".join(
          str(int(occurs(41,1681,41,n))) for n in range(120+1)))
    pairs={k:3 for k in permutations(range(3,14,2),2)}
    for a,b in [(3,5),(3,7),(3,9),(5,7),(5,9),(5,15),(7,9),(7,15)]:
        pairs[a,b]=pairs[b,a]=5 if a+b<=14 else 4
    for a,b in [(21,23),(21,25),(9,27),(11,15),(5,25),(7,21)]:
        pairs[a,b]=pairs[b,a]=2
    compare(pairs,[2,3,5,7,11,13,17,19,23,29,31,37,41])

if __name__=="__main__":main()
