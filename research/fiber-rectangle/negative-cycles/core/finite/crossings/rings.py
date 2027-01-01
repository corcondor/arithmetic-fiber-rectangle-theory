"""Cubic plane duals of the k-sector rings.
Three counts: induced trees, independent Hamilton tours, sector formulas.
The Fourier spectrum uses all characters with the global constraint imposed.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, gcd
from pairs import rings

if not __debug__:
    raise RuntimeError("Run without -O")


def vertices(k):
    return ([(1<<i) for i in range(j,3*k+2,3)] for j in range(2,5))


def words(k):
    # Keep the side omitting d and put b in the top bit.
    z,x,y = vertices(k)
    H = set()
    for r in product((0,1),repeat=k):
        a = sum(z[i] for i in range(k) if r[i])
        a += sum(x[i] for i in range(k) if not(r[i] or r[(i+1)%k]))
        a += sum(y[i] for i in range(k) if not(r[i] and r[(i+1)%k]))
        H.add((a>>2)+(1<<(3*k)))
    for r in product((0,1),repeat=k):
        a = sum(x[i] if u else y[i] for i,u in enumerate(r))
        for j in range(k):
            if r[j]==0:
                # second block uses d=1. Complement before dropping d.
                H.add((a+x[j])>>2 ^ ((1<<(3*k))-1))
    assert len(H)==(k+2)*2**(k-1)
    return H


def tours(k):
    n,triangles,use,_ = rings(k)[0]
    ids = {t:i for i,t in enumerate(triangles)}
    adj = [[] for t in triangles]
    for e,(s,t) in use.items():
        i,j = ids[s],ids[t]
        adj[i].append(j)
        adj[j].append(i)
    H = set()
    def walk(v,vs,path):
        if len(path)==len(triangles):
            if 0 in adj[v] and path[1]<v:
                cycle = {frozenset(p) for p in zip(path,path[1:]+[0])}
                g = [set() for i in range(n)]
                for e,(t,s) in use.items():
                    if frozenset((ids[t],ids[s])) not in cycle:
                        u,w = e
                        g[u].add(w)
                        g[w].add(u)
                def tree(start):
                    stack = [start]
                    seen = {start}
                    while stack:
                        for u in g[stack.pop()]:
                            if u not in seen:
                                stack.append(u)
                                seen.add(u)
                    assert sum(len(g[w]) for w in seen)==2*len(seen)-2
                    return seen
                a = tree(0)
                b = tree(next(iter(set(range(n))-a)))
                assert len(a)+len(b)==n and a.isdisjoint(b)
                A = a if 1 not in a else b
                H.add((sum((1<<u) for u in A)>>2)+(int(0 in A)<<(3*k)))
            return
        for u in adj[v]:
            if not(vs>>u&1):
                walk(u,vs|(1<<u),path+[u])
    walk(0,1,[0])
    return H


def spectrum(k):
    H = words(k)
    assert tours(k)==H
    f = [int(i in H) for i in range(2**(3*k+1))]
    j = 1
    while j < len(f):
        for a in range(0,len(f),2*j):
            for i in range(a,a+j):
                f[i],f[i+j] = f[i]+f[i+j],f[i]-f[i+j]
        j *= 2
    return Counter(f)


def theory(k):
    # Average over defect strings using rank of the polar form.
    hist = Counter()
    for delta in product([0,1],repeat=k):
        t = sum(delta)
        if not t:
            for j in range(k+1):
                prob = Q(comb(k,j),1<<k)
                val = ((k-2*j)<<(k-1))*(-1)**j
                hist[val] += prob*(2**k-2)
                hist[-val] += prob*2**k
                for s in (1,-1):
                    hist[val+s*(1<<k)] += prob
            continue
        if t==1:
            hist[0] += 4
            for s in (1,-1):
                hist[s*(1<<k)] += 2
                hist[s*(1<<(k-1))] += (1<<k)-4
            continue
        splits = [i for i in range(k) if not delta[i]]
        null = sum((a-b)%2 for a,b in zip(splits[1:]+[splits[0]+k],splits)) if splits else gcd(k,2)
        r = k-null
        assert r%2==0
        hist[0] += 2*((1<<k)-(1<<r))
        for s in (1,-1):
            hist[s*(1<<(k-r//2))] += 1<<r
    return {x:int(n*2**k) for x,n in hist.items() if n}


def balance(k):
    u,v = Q(2),Q(1,2)
    for _ in range(k-1):
        u,v = v,v/2+2*u
    prob = (v-1-(-1)**k+Q(1,1<<gcd(k,2)))/(1<<k)
    prob += (1+k-Q(1+6*k,1<<k))/(1<<k)
    # The Walsh term alone is nonzero with probability 2^(2-k) at defect one.
    # At defect zero the sum of k signs can itself be zero or +/-2.
    if k%2==0:
        prob -= Q(comb(k,k//2)*((1<<k)-1)+comb(k,k//2-1),1<<(3*k))
    return 1-prob


if __name__=="__main__":
    for k in range(2,7):
        F = spectrum(k)
        n = sum(F.values())
        H = (k+2)*2**(k-1)
        sym = dict(F)
        assert F==theory(k)
        assert F[H]==1+k%2 and F[-H]==1-k%2 and sum(j*i*i for i,j in F.items())==n*H
        assert Q(F[0],n)==balance(k)
        assert H-max(abs(i) for i in F if abs(i)<H)==2**k
        print("k",k,"tours",H,"balanced",balance(k),"all",sorted(sym.items()))
    for k in (8,12,20,50,100,200):
        print("k",k,"unbalanced",f"{float(1-balance(k)):.10g}")
