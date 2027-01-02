"""Exact descent from states to signed trades and Hamilton cycles.

Use the ASCII rotation format of plantri, not an adjacency matrix.
Python 3.10 or later. No external library required.
"""
from collections import Counter, defaultdict
from itertools import combinations, product
import sys

if not __debug__:
    raise RuntimeError("Run without -O")


def sphere(row):
    n,rot = row.split()
    n = int(n)
    g = [[ord(x)-97 for x in l] for l in rot.split(',')]
    assert n==len(g) and sum(map(len,g))==6*n-12
    faces = set()
    for i,r in enumerate(g):
        assert len(r)>=4 and len(r)%2==0 and len(set(r))==len(r)
        for j,v in enumerate(r):
            w = r[j-1]
            assert set(g[i]).intersection(g[v])=={w,r[(j+1)%len(r)]}
            faces.add(min((i,v,w),(v,w,i),(w,i,v)))
    assert len(faces)==2*n-4
    use = defaultdict(list)
    for t in sorted(faces):
        for i in range(3):
            use[frozenset(t)-{t[i]}].append(t)
    colours = {min(faces):0}
    stack = [min(faces)]
    while stack:
        t = stack.pop()
        for v in t:
            a,b = use[frozenset(t)-{v}]
            u = b if a==t else a
            if u not in colours:
                colours[u] = 1-colours[t]
                stack.append(u)
            assert colours[t]!=colours[u]
    assert len(colours)==len(faces)
    return n,sorted(faces),use,colours


def pairs(edges,root,n):
    A = [sorted(set(t)-set(root)) for t in edges]
    order = sorted(range(len(A)),key=lambda i:len(A[i]))
    r,s = [-1]*len(A),[-1]*len(A)
    def dfs(i,rr,ss):
        if i==len(A):
            yield tuple(r),tuple(s)
            return
        j = order[i]
        for x in A[j]:
            if x in rr:
                continue
            for y in A[j]:
                if x==y or y in ss:
                    continue
                r[j],s[j] = x,y
                yield from dfs(i+1,rr|{x},ss|{y})
    yield from dfs(0,set(),set())


def components(r,s):
    adj = dict(zip(r,s))
    out = []
    while adj:
        x = min(adj)
        vol = set()
        while x in adj:
            vol.add(x)
            x = adj.pop(x)
        assert x in vol and len(vol)%2
        out.append(tuple(sorted(vol)))
    return tuple(out)


def forest(edges,s,root,n):
    top = list(range(n))
    for t,i in zip(edges,s):
        a,b = (top[x] for x in t if x!=i)
        if a==b:
            return False
        top = [a if v==b else v for v in top]
    return len({top[x] for x in root})==3


def tour(edges,s,root,choice,use,n):
    # Outgoing s and white-tree reconstruction.
    def white(t,v):
        f,g = use[frozenset(t)-{v}]
        return f if g==t else g
    white_tree = defaultdict(list)
    for i,(t,v) in enumerate(zip(edges,s)):
        a,b = [white(t,u) for u in t if u!=v]
        white_tree[a].append((b,i))
        white_tree[b].append((a,i))
    P = [frozenset(root)-{choice}]
    stack = [white(root,choice)]
    seen = set(stack)
    while stack:
        a = stack.pop()
        for b,i in white_tree[a]:
            if b not in seen:
                stack.append(b)
                seen.add(b)
                t = edges[i]
                P.append(frozenset(t).intersection(b))
                assert s[i] in P[-1]
    assert len(P)==n-2 and len(set(P))==len(P)
    h = defaultdict(list)
    for e,(a,b) in use.items():
        if e not in P:
            h[a].append(b)
            h[b].append(a)
    assert len(h)==2*n-4 and all(len(v)==2 for v in h.values())
    a,b = root,h[root][0]
    seen = {a}
    while b!=root:
        assert b not in seen
        seen.add(b)
        u,v = h[b]
        a,b = b,(u if v==a else v)
    assert len(seen)==2*n-4
    return frozenset(P)


def analyze(model,root,verify=True):
    n,faces,use,colours = model
    edges = [t for t in faces if t!=root and colours[t]==colours[root]]
    D = {}
    good = {}
    done = Counter()
    for r,s in pairs(edges,root,n):
        blocks = components(r,s)
        d = tuple(frozenset((x,y)) for x,y in zip(r,s))
        D[d] = blocks
        t = sum(1 if (a.index(y)-a.index(x))%3==1 else -1
                for a,x,y in zip(edges,r,s))
        assert t%3==0
        p = t//3
        assert (p-len(blocks))%2==0 and abs(p)<=len(blocks)
        done[s] += (-1)**(((p+n-3)//2)%2)
        good[s] = forest(edges,s,root,n)
    assert D and all(abs(done[s])==int(good[s]) for s in done)
    c = min(map(len,D.values()))
    covers = [k for k,h in D.items() if len(h)==c]
    wt = {s:done[s] for s in done if done[s]}
    assert len(wt)>=2**c and sum(wt.values())==0
    if verify:
        # Check total signed weights on every proper marginal.
        for I in combinations(range(n-3),c-1):
            dif = Counter()
            for s,val in wt.items():
                dif[tuple(s[i] for i in I)] += val
            assert not any(dif.values())
        found = None
        for I in combinations(range(n-3),c):
            dif = Counter()
            for s,val in wt.items():
                dif[tuple(s[i] for i in I)] += val
            if any(dif.values()):
                found = I
                break
        assert found is not None
        if len(wt)==2**c:
            # At equality, every remaining coordinate is constant or
            # a function of exactly one of the binary coordinates.
            assert len(dif)==2**c and all(abs(x)==1 for x in dif.values())
            assert all(len({s[i] for s in wt})==2 for i in found)
            for j in range(n-3):
                assert any(len({(s[i],s[j]) for s in wt})==2 for i in found)
        tours = {tour(edges,s,root,i,use,n) for s in wt for i in root}
        assert len(tours)==3*len(wt)
    # Marked peripheral incidences.
    marks = [(i,next(iter(set(t)-set(root)))) for i,t in enumerate(edges)
             if set(t)&set(root)]
    for I in combinations(marks,c):
        A = 0
        for d in covers:
            h = D[d]
            if len({next(j for j,u in enumerate(h) if v in u) for i,v in I})==c:
                A += 1
        if A:
            # Choose both possible values of each selected coordinate.
            dif = Counter()
            for s,val in wt.items():
                dif[tuple(s[i] for i,v in I)] += val
            assert len(dif)==2**c and all(abs(x)==A for x in dif.values())
            assert len(wt)>=2**c*A
    return c,len(wt),len(covers),len(D)


# Included plane maps. Rotations from plantri 5.8, with explicit roots.
SAMPLES = [
    ((1, 2, 1, 1), '6 bcde,aefc,abfd,acfe,adfb,bedc', (0, 1, 4)),
    ((2, 4, 1, 1), '11 bcdefg,aghc,abhd,achije,adjf,aejg,afjkhb,bgkidc,dhkj,dikgfe,gjih', (0, 1, 6)),
    ((3, 8, 1, 1), '14 bcdefghi,aijc,abjkld,acle,adlkmf,aemg,afmknh,agni,ahnkjb,bikc,cjingmel,cked,ekgf,gkih', (0, 1, 8)),
    ((4, 16, 1, 1), '17 bcdefghijk,aklc,ablmnd,acne,adnmof,aeog,afomph,agpi,ahpmqj,aiqk,ajqmlb,bkmc,clkqipgoen,cmed,emgf,gmih,imkj', (0, 1, 10)),
    ((2, 6, 2, 2), '13 bcdefg,aghijc,abjd,acje,adjklf,aelg,aflmhb,bgmi,bhmlkj,bikedc,ejil,ekimgf,glih', (0, 5, 4)),
    ((1, 4, 2, 2), '14 bcdefg,aghc,abhijd,acje,adjklf,aelg,aflmhb,bgmnic,chnj,cinked,ejnl,eknmgf,glnh,hmlkji', (0, 1, 6)),
]


def rings(k):
    assert k>=2
    b,d = 0,1
    z,x,y = (lambda i: 2+3*(i%k),lambda i: 3+3*(i%k),lambda i: 4+3*(i%k))
    g = [[v for i in range(k) for v in (z(i),x(i))],
         [v for i in reversed(range(k)) for v in (z(i+1),y(i))]]
    for i in range(k):
        g += [[b,x(i-1),y(i-1),d,y(i),x(i)],
              [b,z(i),y(i),z(i+1)],
              [d,z(i+1),x(i),z(i)]]
    return sphere(str(len(g))+" "+",".join("".join(chr(97+v) for v in reversed(r)) for r in g)),(b,z(0),x(0))


if __name__=="__main__":
    print("order root : c states minimizers all-covers")
    for expected,line,root in SAMPLES:
        model = sphere(line)
        result = analyze(model,root)
        assert result==expected
        print(model[0],root,":",*result)
    for k in range(2,10):
        model,root = rings(k)
        result = analyze(model,root,k<=7)
        assert result==(k-1,2**(k-1),1,1)
        print("ring",k,":",*result)
