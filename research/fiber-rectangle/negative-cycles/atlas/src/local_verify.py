"""Audit the compiled local tables using independent rooted path counts.

The slow mode also loads every non-singleton original NCV row. The input
tables can be regenerated with local_counts.cpp and vertex_deck.cpp.
"""
import argparse
from collections import Counter, defaultdict
from itertools import combinations
from math import comb
from pathlib import Path

from local_check import ROOT, counts

if not __debug__:
    raise RuntimeError("run without -O")


def code(word):
    low, sep, high = word.partition(',')
    return int(low), int(high) if sep else 0


def orig(n):
    suf = {12: "_0_110", 13: "_0_143"}.get(n, "")
    with (ROOT/f"collisions_{n}{suf}.txt").open("rt") as src:
        for pos, line in enumerate(src, 1):
            fields = line.replace("NCV ", "").replace("classes ", "").split()
            y = list(map(int, fields[1:n-1]))
            w = 1 if n <= 11 or y[0]*2 == comb(n, 3) else 2
            codes = set(map(code, fields[n-1:]))
            assert int(fields[0]) == len(codes) >= 2
            assert n <= 11 or y[0]*2 <= comb(n, 3)
            yield pos, w, y, codes


def tables(quick):
    rows = (ROOT/"local_counts.txt").read_text().splitlines()
    assert rows[-1] == "PASS"
    stats = {}
    for line in rows[1:-1]:
        n, t, g, h, lost, pairs, mx, sep = map(int, line.split())
        assert (n, t) not in stats and lost == h-g and h >= 2*g
        assert (sep == -1 if t >= 10 else 0 <= sep <= h)
        if g:
            assert 2 <= mx <= 6 and lost <= pairs <= h*(mx-1)//2
        else:
            assert mx == 1 and h == lost == pairs == 0
        stats[n, t] = (g, h, lost, pairs, mx, sep)
    assert set(stats) == {(n,t) for n in range(8,14) for t in range(14)}
    for n in range(8,14):
        assert stats[n,12][:2] == (0,0)
        assert stats[n,0][1] == [19,44,1007,5150,77051,925796][n-8]
        for seq in ((0,1,3,13),(0,2,3,7,8,11,12),(0,4,5,10),(4,6,7),(4,9)):
            for p,q in zip(seq,seq[1:]):
                assert all(stats[n,p][i]>=stats[n,q][i] for i in (1,2,3,4))
        if n%2:
            assert stats[n,7][-1] == 0
    links = defaultdict(set)
    quantities = Counter()
    request = defaultdict(dict)
    for name in ("local_vertex", "local_residual"):
        for line in (ROOT/(name+".txt")).read_text().splitlines():
            n,t,w,ln,x,y = line.split()
            n,t,w,ln = map(int, (n,t,w,ln))
            assert (name == "local_vertex") == (t == 13)
            k = {0:8,5:10,8:11,10:12,13:13}[t]
            assert w in (1,2) and code(x)!=code(y)
            cp = tuple(sorted(map(code, (x,y))))
            z = k,w,cp
            assert z not in links[n,ln]
            links[n,ln].add(z)
            quantities[n,k] += w
    for n in range(8,14):
        for t in (8,10,11,12,13):
            assert stats[n,t][3] == quantities[n,t] and stats[n,t][4] <= 2
    assert sum(quantities[n,13] for n in range(11,14)) == 26877
    obs = Counter()
    valid = Counter()
    for line in (ROOT/"vertex_deck.txt").read_text().splitlines():
        a = line.split()
        if a[0]=="n":
            n = int(a[1])
            assert int(a[-1]) == sum(k==13 for (m,ln),r in links.items() if m==n for k,w,p in r)
        elif a[0]=="first":
            k,num,ln = map(int,(a[1],a[4],a[-1]))
            assert len(a)==8 and 6<=k<n and k not in request[n]
            v = [cp for t,w,cp in links[n,ln] if t==13]
            assert len(v)==1
            request[n][k] = (ln,v[0])
            valid[n] += num
        else:
            assert line=="PASS"
    assert valid == Counter({11:74,12:279,13:26524})
    assert [max(request[n]) for n in (11,12,13)] == [6,9,8]
    if not quick:
        for n in range(8,14):
            g = h = lost = pairs = 0
            mx = 1
            for ln,w,y,codes in orig(n):
                m = len(codes)
                g += w
                h += w*m
                lost += w*(m-1)
                pairs += w*comb(m,2)
                mx = max(mx,m)
                for t,w2,cp in links.get((n,ln),()):
                    assert w == w2 and set(cp)<=codes
                    obs[n,t] += w
            assert (g,h,lost,pairs,mx) == stats[n,0][:5]
        assert obs == quantities
        print("checked against all original non-singleton vectors",flush=True)
    return request


def at_vertices(n, data, r):
    # The two endpoint labels occur n-1 times each, once per pair.
    c = Counter(z for (a,b),w in data['all'][r] for z in (a,b))
    assert sum(c.values())==n*(n-1) and all(t%(n-1)==0 for t in c.values())
    return Counter({p:t//(n-1) for p,t in c.items()})


def run(quick):
    request = tables(quick)
    print("table checks passed",flush=True)
    for n, cases in sorted(request.items()):
        for k,(pos,(p,q)) in sorted(cases.items()):
            if quick and (n!=12 or k!=9):
                continue
            a,v = counts(n,p)
            b,w = counts(n,q)
            assert a==b
            first = next(r for r in range(3,n) if at_vertices(n,v,r)!=at_vertices(n,w,r))
            assert first == k
            print("n",n,"row",pos,"first",k,flush=True)
            if (n,k)==(12,9):
                print("common",*a)
                for tab in (v,w):
                    c = at_vertices(n,tab,k)
                    print("counts",sorted(x[-1] for x in c.elements()))
    print("PASS",flush=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('--quick',action='store_true')
    run(parser.parse_args().quick)
