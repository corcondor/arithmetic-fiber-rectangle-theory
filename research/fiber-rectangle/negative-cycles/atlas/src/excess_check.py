"""Independent verification of orbit counts and the exceptional single-colour pairs.
Only the standard library and the supplied ports and cover modules are used.
"""
from itertools import combinations, permutations, product, combinations_with_replacement
from math import prod, factorial
from collections import Counter
from pathlib import Path
import sys
from ports import profile, signs, decode, coloured_count
from cover import direct

if not __debug__:
    raise RuntimeError("Run without -O")
OUT = Path(__file__).resolve().parents[1]/"results"

def orbit(sizes, complement):
    sets = []
    colours = []
    for i,k in enumerate(sizes):
        sets.append(list(range(len(colours),len(colours)+k)))
        colours.extend([i]*k)
    edges = {}
    for i,j in combinations(range(len(colours)),2):
        edges.setdefault((colours[i],colours[j]), []).append((i,j))
    x = 0
    for perm in product(*(permutations(s) for s in sets)):
        pi = [b for a in perm for b in a]
        ways = 1
        for vals in edges.values():
            unseen = set(vals)
            lens = []
            while unseen:
                a,b = next(iter(unseen))
                size = 0
                while (a,b) in unseen:
                    unseen.remove((a,b))
                    a,b = sorted((pi[a],pi[b]))
                    size += 1
                lens.append(size)
            ways *= 1<<len(lens)
            if complement and not all(i%2==0 for i in lens):
                ways //= 2
        x += ways
    u,v = divmod(x,prod(factorial(t) for t in sizes))
    assert not v
    return u

def distinct(X,Y,n):
    def degree(R):
        return [sum(i in edge for edge in R) for i in range(n)]
    a,b = degree(X),degree(Y)
    for p in permutations(range(n)):
        if not all(a[i]==b[p[i]] for i in range(n)):
            continue
        if {tuple(sorted((p[i],p[j]))) for i,j in X}==Y:
            return False
    return True

def pairs():
    left = []
    coarse = {}
    bcol = []
    fine = []
    for line in (OUT/"coarse_ports.txt").read_text().splitlines():
        a = line.split()
        if a[0]=="order":
            n = int(a[1])
            q = int(a[3])
            z = orbit([n],False) if q==1 else coloured_count(n)
            assert z==int(a[5])
            assert int(a[-3])==0
            assert int(a[-1])==(6-2*q if n==8 else 0)
            coarse[n,q] = z
        elif a[0]=="fine":
            assert a[-2:]==["remain","0"]
            fine.append(int(a[1]))
        else:
            assert a[:2]==["8","remains"]
            x,s = map(int,a[2].split(","))
            y,t = map(int,a[3].split(","))
            if s:
                assert x==y and x in [68385,208632831] and (s,t)==(99,156)
                bcol.append(x)
                continue
            assert not t
            left.append((x,y))
    assert sorted(bcol)==[68385,208632831] and fine==list(range(3,9))
    assert len(coarse)==12 and len(set(left))==4
    print("ordinary and bicoloured orbit totals",sorted(coarse.items()))
    for x,y in sorted(left):
        X,Y = decode(8,x),decode(8,y)
        assert distinct(X,Y,8)
        P,Q = [profile(signs(8,z),[0]*8) for z in (X,Y)]
        assert P==Q and len(P)==35
        b,c = [direct(8,z) for z in (X,Y)]
        assert b==c
        print(x,y,"different ordinary graphs; same",len(P),"terms; vector",b)

def cores():
    data = (OUT/"excess.txt").read_text()
    labels = ["5","6","42","33","322","52","43","422","332","3222"]
    tests = {z:0 for z in labels}
    computed = {}
    found = set()
    total = 0
    for line in data.splitlines():
        a = line.split()
        if a[1]=="order":
            shape = list(map(int,a[0]))
            z = orbit(shape,True)
            assert int(a[2])==sum(shape) and int(a[6])==z
            computed[a[0]] = z
        elif a[1]=="pending":
            assert a[0]=="422" and a[3:6]==["swaps","0","signs"]
            p = tuple(map(int,a[2].strip(",").split(",")))
            x,y = map(int,a[8].split(":"))
            b = int(a[6])
            assert a[7]=="anchor" and len(p)==6
            assert (x,y,p,b) not in found
            found.add((x,y,p,b))
            assert p[1]==p[2]==p[5]==0 and p[0] in (0,12)
            # Rows of the two 4 by 2 incidence blocks give coordinates on F_2^2.
            A,B = p[3:5]
            assert all((z>>(2*i))&3 in [1,2] for z in [A,B] for i in range(4))
            coord = [((A>>(2*i))&1,(B>>(2*i))&1) for i in range(4)]
            assert len(set(coord))==4
            L = [tuple(i^j for i,j in zip(coord[a],coord[b])) for a,b in combinations(range(4),2)]
            assert all(len({p[0]>>i&1 for i,x in enumerate(L) if x==l})==1 for l in set(L))
            def parity(m):
                a = {(m>>i&1)^u^v for i,(u,v) in enumerate(coord)}
                assert len(a)==1 and m>>4&3 in (1,2) and m>>6&3 in (1,2)
                return a.pop() ^ (m>>4&1) ^ (m>>6&1)
            assert parity(x)!=parity(y)
            assert b in range(8 if p[0] else 4)
        else:
            assert a[1]=="singletons" and a[-2]=="unresolved"
            assert int(a[-1])==(112 if a[0]=="422" and a[2]=="1" else 0)
            assert sum(map(int,a[0]))+int(a[2])>=9
            tests[a[0]] += int(a[6])
            total += int(a[6])
    assert sorted(computed)==sorted(labels)
    assert len(found)==112 and len({p for x,y,p,b in found})==4
    print("all survivors certified by the parity test",len(found))
    print("block complement orbit counts",computed)
    print("sign tests and total",tests,total)

def tests():
    # Verify the list of sizes from the excess and the singleton bound.
    shapes=set()
    for r in range(1,6):
        for s in combinations_with_replacement(range(2,7),r):
            e = sum(s)-r
            if e<=5 and max(s)>2 and sum(s)+e>=9:
                shapes.add("".join(map(str,s[::-1])))
    assert shapes=={"5","6","42","33","322","52","43","422","332","3222"}
    print("sizes from the excess",sorted(shapes))
    cores()
    pairs()
    print("PASS")

if __name__=="__main__":
    tests()
