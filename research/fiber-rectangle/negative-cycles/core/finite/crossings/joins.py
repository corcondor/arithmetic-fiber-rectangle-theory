"""Small exact tests for exchange, odd cuts, f-factors and dimer reductions."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product, permutations
from math import factorial, prod
from cubic import cycles, edges_of, order_trace


def deg(h,E):
    x=[0]*h
    for i,j in E:
        x[i]+=1
        x[j]+=1
    return x


def boundary(E):
    z=0
    for i,j in E:
        z^=(1<<i) | (1<<j)
    return z


def sub(E,s):
    return [E[i] for i in edges_of(s)]


def cut(E,s):
    return sum(((s>>a)^(s>>b))&1 for a,b in E)


def no_bridge(h,E):
    return all(cut(E,s)!=1 for s in range(1,1<<(h-1)))


def forest(h,E):
    a=list(range(h))
    for i,j in E:
        u,v=a[i],a[j]
        if u==v:
            return False
        a=[v if b==u else b for b in a]
    return True


def poly(h,E):
    # Fixed order. Multiplication by normalized swap or by minus one.
    p=Counter()
    for s in range(1<<len(E)):
        a=list(range(h))
        for i,j in sub(E,s):
            a[i],a[j]=a[j],a[i]
        k=s.bit_count()+cycles(a)-h
        assert k>=0 and k%2==0
        p[k]+=(-1)**(len(E)-s.bit_count())
    return {k:v for k,v in p.items() if v}


def test_order(h,E):
    a=sum((-1)**(len(E)-s.bit_count()) for s in range(1<<len(E))
          if forest(h,sub(E,s)))
    b=no_bridge(h,E)
    assert bool(a)==b
    for F in set(permutations(E)):
        t=poly(h,F)
        assert bool(t)==b and t.get(0,0)==a
    return a


def tests_threshold():
    E=list(combinations(range(4),2))
    for d in [(1,)*6,(2,6,2,7,3,5),(1,2,1,2,1,2)]:
        best={}
        for s in range(1<<6):
            T=boundary(sub(E,s))
            c=sum(d[i] for i in edges_of(s))
            best[T]=min(best.get(T,c),c)
        tight=Counter()
        for n in product(range(4),repeat=6):
            H=[e for i,e in enumerate(E) for _ in range(n[i])]
            if not no_bridge(4,H):
                continue
            w=sum(a*b for a,b in zip(d,n))
            T=boundary(H)
            assert w>=3*best[T]
            if w==3*best[T]:
                tight[T]+=1
                if 1 not in n:
                    assert 2 not in n
                for i in range(6):
                    choices={s>>i&1 for s in range(64) if boundary(sub(E,s))==T
                             and sum(d[j] for j in edges_of(s))==best[T]}
                    if len(choices)==1:
                        assert n[i]==3*next(iter(choices))
        assert set(tight)==set(best)
        print("cut inequalities K4",d,"tight multiplicities",sum(tight.values()))


def test_mean():
    # exact iid strengths (-1,-1,+2), including the means of repeated powers
    E=list(combinations(range(4),2))
    coef=Counter()
    exps=[]
    for n in product(range(4),repeat=6):
        if sum(n)!=6:
            continue
        H=[e for i,e in enumerate(E) for _ in range(n[i])]
        if boundary(H)!=15 or not no_bridge(4,H):
            continue
        val=order_trace(4,H,[2,3,5])
        m=prod(2*(-1)**a+2**a for a in n)
        exps.append((n,val[2]/prod(factorial(a) for a in n)))
        for N in val:
            coef[N]+=val[N]*Q(m,3**6*prod(factorial(a) for a in n))
    for N in coef:
        c=Q(2*(1-N*N),3*N**3)
        assert coef[N]==3*c*c
    raw=sum(c for n,c in exps)
    assert raw>0
    assert all(c>0 for n,c in exps)
    direct=Q()
    for v in product((-1,-1,2),repeat=6):
        direct+=sum(c*prod(b**a for a,b in zip(n,v)) for n,c in exps)
    assert direct/3**6==coef[2]
    print("K4 full beta^6, monomials",len(exps),"all strengths 1",raw,
          "disorder mean",*(str(coef[N]) for N in (2,3,5)))


def dimer(h,E,T,scale):
    """Padded triangle cycles, optional path of diamonds per edge."""
    ports=[[] for _ in range(h)]
    for i,(u,v) in enumerate(E):
        ports[u].append(i)
        ports[v].append(i)
    p=[[] for _ in E]
    n=0
    B=[]
    for v,row in enumerate(ports):
        s=max(3,len(row))
        s+=((T>>v)^s)&1
        for j in range(s):
            a=n+3*j
            B.extend([(a,a+1),(a+1,a+2),(a+2,a),(a+2,n+3*((j+1)%s)+1)])
            if j<len(row):
                p[row[j]].append(a)
        n+=3*s
    for i,(u,v) in enumerate(p):
        for _ in range(scale[i]):
            B.extend([(u,n),(n,n+2),(n,n+3),(n+1,n+2),(n+1,n+3),(n+2,n+3)])
            u=n+1
            n+=4
        B.append((u,v))
    assert len({tuple(sorted(e)) for e in B})==len(B)
    assert max(deg(n,B))<=3
    return n,B


def dimercount(h,E):
    nb=[0]*h
    for i,j in E:
        nb[i]|=1<<j
        nb[j]|=1<<i

    @lru_cache(None)
    def solve(s):
        if s==0:
            return 1
        u=min(edges_of(s),key=lambda i:(nb[i]&s).bit_count())
        return sum(solve(s^(1<<u)^(1<<v)) for v in edges_of(s&nb[u]))
    return solve((1<<h)-1)


def test_count():
    for h,E in [(2,[(0,1)]),(3,[(0,1),(0,2),(1,2)]),
                (4,[(0,1),(0,2),(0,3)]),(4,list(combinations(range(4),2)))]:
        L=len(E)
        for T in range(1<<h):
            # Include impossible boundaries.
            U=[s for s in range(1<<L) if boundary(sub(E,s))==T]
            for d in [[0]*L,[1]*L,[(i%3)+1 for i in range(L)]]:
                N,F=dimer(h,E,T,d)
                D=dimercount(N,F)
                assert D==2**h*sum(1<<sum(d[i] for i in edges_of(((1<<L)-1)^s))
                                    for s in U)
            if U:
                t=min(s.bit_count() for s in U)
                m=sum(s.bit_count()==t for s in U)
                R=L+3
                z=dimercount(*dimer(h,E,T,[R]*L))
                p=Q(z,1<<(h+R*(L-t)))
                assert 0<=p-m<=Q(1,8)
        print("dimer map",h,L,"all boundaries and scales passed")


def slack(h,E,T,cap):
    # f-factor completion iff all prescribed degrees are attainable.
    D=deg(h,E)
    f=[]
    H=E[:]
    n=h
    for i in range(h):
        u=(T>>i)&1
        b=min(cap,D[i])
        b-=(b^u)&1
        if b<0:
            return None
        f.append(b)
        for _ in range((b-u)//2):
            H.extend([(i,n),(i,n+1),(n,n+1)])
            n+=2
    return n,H,f+[1]*(n-h)


def fsolve(n,H,f):
    # Exhaustion with zero/full-degree propagation.
    nb=[0]*n
    for u,v in H:
        nb[u]|=1<<v
        nb[v]|=1<<u

    def rec(mask,D):
        if not mask:
            return True
        for i in edges_of(mask):
            if D[i]<0 or D[i]>(nb[i]&mask).bit_count():
                return False
        i=min(edges_of(mask),key=lambda j:min(D[j],(nb[j]&mask).bit_count()-D[j]))
        for s in combinations(edges_of(mask&nb[i]),D[i]):
            d=D[:]
            for j in s:
                d[j]-=1
            if rec(mask^(1<<i),d):
                return True
        return False
    return rec((1<<n)-1,f)


def test_slack():
    n=0
    for m in range(64):
        E=sub(list(combinations(range(4),2)),m)
        for cap in range(4):
            ok=set()
            for s in range(1<<len(E)):
                H=sub(E,s)
                if max(deg(4,H))<=cap:
                    ok.add(boundary(H))
            for T in range(16):
                F=slack(4,E,T,cap)
                assert ((F is not None) and fsolve(*F))==(T in ok)
                n+=1
    print("prescribed parity and caps",n,"exhaustive instances passed")


def run():
    for h,E in [(2,[(0,1)]*3),(3,[(0,1),(1,2)]*2),
                (3,[(0,1),(1,2),(0,2)]),(4,[(0,1),(1,2),(2,0),(2,3)]),
                (4,list(combinations(range(4),2))),(3,[(0,1),(1,2)]*3)]:
        v=test_order(h,E)
        print("order invariant",h,len(E),v)
    tests_threshold()
    test_mean()
    test_slack()
    test_count()
    print("all checks passed")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    run()
