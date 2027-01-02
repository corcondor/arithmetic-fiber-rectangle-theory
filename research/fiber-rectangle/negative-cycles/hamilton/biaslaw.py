"""Exact finite checks for biaslaw.tex. Python 3.10+, standard library only."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, prod

if not __debug__:
    raise RuntimeError("Run with assertions")


def templates(n):
    E = list(combinations(range(n), 2))
    ans = {}
    for delta in (-1, 1):
        for tail in product((-1, 1), repeat=n-1):
            x = (1,) + tail
            mask = sum((delta*x[i]*x[j] < 0) << k for k, (i, j) in enumerate(E))
            ans[mask] = delta
    return ans


def switch(n, E, bank, a, d, record=None):
    # a/d is the raw probability of a minus sign. The mask encodes a template.
    def cost(mask):
        return sum(d-x if mask >> k & 1 else x for k, x in enumerate(a))
    best = min((cost(z), z) for z in bank)
    b, mask = best
    r = tuple(d-x if mask >> k & 1 else x for k,x in enumerate(a))
    assert 2*b <= d*len(E)
    for i in range(n):
        assert 2*sum(x for x,e in zip(r,E) if i in e) <= (n-1)*d
    t = [[1]*n for _ in range(n)]
    for x, (i,j) in zip(a,E):
        t[i][j] = t[j][i] = -1 if 2*x>d else 1
    approx = []
    for i in range(n):
        for delta in (-1,1):
            y = [delta*s for s in t[i]]
            y[i] = 1
            z = sum((delta*y[k]*y[l] < 0) << j for j,(k,l) in enumerate(E))
            assert bank[z] == delta
            approx.append((cost(z), z))
    beta, chosen = min(approx)
    assert b <= beta and beta*n <= b*(5*n-4)
    if 4*b < n*d:
        assert (beta,chosen) == best
    if record is not None:
        record[0] += 1
        record[1] += int(beta>b)
        record[2] += int(4*b < n*d)
        if b:
            record[3] = max(record[3], F(beta,b))
    return r, bank[mask], mask


def check_anchors(n, d):
    E = tuple(combinations(range(n),2))
    bank = templates(n)
    tally = [0,0,0,F(1)]
    for a in product(range(d+1), repeat=len(E)):
        switch(n, E, bank, a, d, tally)
    print("anchor",n,"denominator",d,"cases,misses,small,maxRatio",*tally)


def tour_masks(n, E):
    ids = {e:i for i,e in enumerate(E)}
    for z in permutations(range(1,n)):
        if z[0] > z[-1]:
            continue
        v = (0,)+z+(0,)
        yield sum(1 << ids[min(i,j),max(i,j)] for i,j in zip(v,v[1:]))


def hosts(n,E,tours):
    for g in range(1 << len(E)):
        h = tuple(t for t in tours if t & g == t)
        if h:
            freq = {i:sum((t>>i)&1 for t in h) for i in range(len(E)) if g>>i&1}
            assert sum(freq.values()) == len(h)*n
            yield g,h,freq


def mask_values(E,a,d):
    # Independent sign masks with probabilities a_i/d, numerator on scale d^N.
    ans = [(0,1)]
    for k,x in enumerate(a):
        ans = ([(y,z*(d-x)) for y,z in ans] if x<d else []) + (
               [(y+(1<<k),z*x) for y,z in ans] if x else [])
    assert sum(z for y,z in ans)==d**len(E)
    return ans


def overlap_tables(E,a,d):
    # For a set B the entry is d^N times the mean sign on B.
    N = len(E)
    out = [d**N]
    for x in a:
        out += [v//d*(d-2*x) for v in out]
    return out


def pcheck(n,E,tours,graphs,a,d,bank,ps,tally):
    N=len(E)
    r, delta, mask = switch(n,E,bank,a,d)
    R=sum(r)
    scale=d**N
    signs = mask_values(E,a,d)
    tab=overlap_tables(E,r,d)
    # The single tour is uniform after averaging over conditioned hosts.
    full=sum(tab[t] for t in tours)
    miss=sum(prod(d-r[i] if t>>i&1 else d for i in range(N)) for t in tours)
    first=Counter()
    zeros=Counter()
    same=Counter()
    K=Counter()
    second=Counter()
    gap=Counter()
    cost=Counter()
    edges=Counter()
    # Accumulate before assigning any host probability. No floats enter.
    for g,h,q in graphs:
        m=g.bit_count()
        H=len(h)
        edges[m]+=1
        f=s=z=mono=hits=err=0
        for y,weight in signs:
            neg=(y^mask)&g
            k=neg.bit_count()
            pcount=sum((neg&t).bit_count()%2 for t in h)
            signsum=H-2*pcount
            assert signsum==delta**n*sum(1-2*((y&t).bit_count()%2) for t in h)
            f+=weight*signsum
            s+=weight*signsum**2
            z+=weight*(k==0)
            mono+=weight*(pcount in (0,H))
            hits+=weight*k
            all_hits=sum(v for i,v in q.items() if neg>>i&1)
            assert 0<=pcount<=all_hits and (k or pcount==0)
            err+=weight*abs(m*all_hits-n*k*H)
        assert f==sum(tab[t] for t in h)
        assert s==sum(tab[t^u] for t in h for u in h)
        assert z==prod(d-r[i] if g>>i&1 else d for i in range(N))
        assert z<=mono
        first[m]+=F(f,H)
        second[m]+=F(s,H*H)
        zeros[m]+=z
        same[m]+=mono
        K[m]+=hits
        gap[m]+=F(err,H*m)
        cost[m]+=F(sum(abs(m*v-n*H) for v in q.values()), H*m)
    # Exchangeability already holds in each edge-count layer.
    for m,cnt in edges.items():
        assert first[m]*len(tours)==cnt*full
        assert K[m]*N*d==m*R*cnt*scale
        assert gap[m]*N*d<=cost[m]*R*scale
        assert 0<=second[m]<=cnt*scale
        assert same[m]<=second[m]
    for j,l in ps:
        weight={m:j**m*(l-j)**(N-m) for m in edges}
        def S(row):
            return sum(row[m]*w for m,w in weight.items())
        total=S(edges)*scale
        bottom=prod(l*d-j*x for x in r)
        factor=(l*d)**N
        assert bottom*total*miss<=S(zeros)*factor*len(tours)*scale
        assert S(zeros)*factor<=bottom*total
        assert S(zeros)<=S(same)<=S(second)<=total
        assert S(K)*l*d>=total*j*R
        assert S(K)*l*d*N<=total*(j*R*N+(l-j)*n*R)
        assert S(first)*len(tours)*scale==total*full
        tally[0]+=1
        tally[1]+=int(S(zeros)<S(same))
        tally[2]+=int(S(zeros)*factor<bottom*total)
        tally[3]+=int(S(first)==0)


def experiments(n):
    E=tuple(combinations(range(n),2))
    tours=tuple(tour_masks(n,E))
    graphs=tuple(hosts(n,E,tours))
    bank=templates(n)
    print("host",n,"tours",len(tours),"labelled conditional graphs",len(graphs))
    tally=[0,0,0,0]
    if n==4:
        d=2
        seq=product(range(3),repeat=len(E))
    else:
        d=4
        seq=[(0,)*len(E),(d,)*len(E),(2,)*len(E),
             (4,)+(0,)*(len(E)-1),(1,)+(0,)*(len(E)-1),
             tuple(2 if i==0 else 0 for i,j in E),
             tuple((i+2*j)%5 for i,j in E),
             tuple(4 if j-i in (1,n-1) else 0 for i,j in E),
             tuple((2 if i==0 else (3 if j==n-1 else 1)) for i,j in E)]
    for a in seq:
        pcheck(n,E,tours,graphs,a,d,bank,[(1,3),(1,2),(4,5),(1,1)],tally)
    print("weighted cases,strict inclusion,strict upper,mean zero", *tally)


def rare_examples():
    for n in (4,5,6,12,50,100):
        N=comb(n,2)
        # Complete graph. A specified single negative edge is used with
        # probability 2/(n-1) and a uniform tour may include or avoid it.
        x=F(n,N)
        assert 0<x<1 and F(n*x,2)==1+F(1,n-1)
        # Diffuse versus one fair star. Both have R=(n-1)/2.
        assert F(N,n)==F(n-1,2)
        assert F((n-2)**n,n**n)>0
        print("complete",n,"one reversal",x,"diffuse mean",f"{(n-2)**n/n**n:.9f}",
              "fair star mean 0")


if __name__=="__main__":
    experiments(4)
    experiments(5)
    for n,d in ((4,4),(5,2),(6,1)):
        check_anchors(n,d)
    rare_examples()
