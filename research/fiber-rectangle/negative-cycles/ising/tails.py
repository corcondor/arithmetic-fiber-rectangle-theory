"""Long tails with equal negative cycle vectors. Standard library, Python 3.10+.

Use direct graph subsets for the small cores, simple paths for the full cycle
vectors, matrix powers for the traces and two spin recurrences for the energy.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial
from spin import clique, ij, energy, bouquet, coeff, kappa


def core(star):
    inner=[(1,2),(1,3),(1,4)] if star else [(1,2),(1,3),(2,3)]
    return inner+[(0,i) for i in range(1,5)]


def rooted_paths(star):
    E=core(star)
    out=Counter()
    for j in range(len(E)+1):
        for F in combinations(E,j):
            deg=Counter(v for e in F for v in e)
            if max(deg.values(),default=0)>2:
                continue
            groups=list(range(5))
            for u,v in F:
                s,t=groups[u],groups[v]
                if s==t:
                    break
                groups=[s if x==t else x for x in groups]
            else:
                out[j,len(deg)-j,deg[0]]+=1
    return out


def graphs(slots,isolates=0):
    E=[]
    n=0
    for star,t in slots:
        E.extend((i+n,j+n) for i,j in core(star))
        E.extend((n if i==0 else n+4+i,n+5+i) for i in range(t))
        n+=5+t
    return n+isolates,E


def difference(a,b):
    # First minus second. A is the cone over a star, B over a triangle and isolate.
    return graphs([(True,a),(False,b)]),graphs([(True,b),(False,a)])


def matrix(G):
    n,E=G
    s=clique(n,E)
    return [[0 if u==v else s[ij(u,v)] for v in range(n)] for u in range(n)]


def powers(G,limit):
    s=matrix(G)
    t=s
    yield s
    for _ in range(1,limit):
        t=[[sum(x*y for x,y in zip(u,v)) for v in s] for u in t]
        yield t


def traces(G,limit):
    return [sum(row[i] for i,row in enumerate(t)) for t in powers(G,limit)]


def scalar(G):
    a,b,c,d,e,_,_,h=powers(G,8)
    n=len(a)
    return (11*sum(c[i][i]*h[i][i] for i in range(n))+
            sum(-10*b[i][j]**2*c[i][j]*d[i][j]+18*c[i][i]*a[i][j]*c[i][j]*e[j][j]
                +15*b[i][j]*c[i][j]**2*d[i][j] for i,j in product(range(n),repeat=2)))


def cycles(G):
    # Dynamic program for all simple cycles with a fixed least vertex.
    n,E=G
    s=matrix(G)
    sums=[0]*(n+1)
    for root in range(n-2):
        paths={(1<<root,root):1}
        for j in range(2,n-root+1):
            new=Counter()
            for (mask,u),z in paths.items():
                for v in range(root+1,n):
                    if not mask>>v&1:
                        new[mask|1<<v,v]+=z*s[u][v]
            if j>=3:
                sums[j]+=sum(z*s[u][root] for (mask,u),z in new.items())
            paths=new
    out=[]
    for j in range(3,n+1):
        N=comb(n,j)*factorial(j-1)//2
        q,r=divmod(2*N-sums[j],4)
        assert r==0 and 0<=q<=N
        out.append(q)
    return out


def weight(a,b):
    return -2*(kappa(a+b)-(3-Q(1,a)-Q(1,b))*kappa(a)*kappa(b))


def check_weights():
    count=0
    for d in range(6,13):
        for a in range(3,d//2+1):
            b=d-a
            z=coeff(bouquet(a,b))
            assert z==weight(a,b)<0
            print("bouquet",a,b,z)
            count+=1
    for a in range(3,51):
        for b in range(a,51):
            assert weight(a,b)<0
    print("labelled coupling calculations",count)


def check_swaps():
    p=rooted_paths(True)
    assert p==rooted_paths(False)
    print("rooted paths (edges,components,root degree)",sorted(p.items()))
    for n in range(11,41):
        a=(n-11)//2
        b=n-10-a
        g,h=difference(a,b)
        assert g[0]==h[0]==n and a<b
        d=a+6
        gap=3*(-2)**(d-1)
        x,y=traces(g,d),traces(h,d)
        assert x[:-1]==y[:-1] and x[-1]-y[-1]==4*d*gap
        print("n",n,"tails",a,b,"degree",d,"trace difference",x[-1]-y[-1])
        if n<=14:
            bg,bh=cycles(g),cycles(h)
            assert bg==bh
            print("  common b",bg)
        if n<=15:
            c,e=[energy(m,clique(m,F),d) for m,F in (g,h)]
            assert c[:d]==e[:d] and c[d]-e[d]==gap*weight(3,d-3)
            print("  energy difference",c[d]-e[d])
        if n==25:
            assert scalar(g)==scalar(h)
            print("  common extra scalar",scalar(g))
    # Four interchangeable pieces, with several instances of the shortest length.
    left=graphs([(True,2),(True,2),(False,4),(False,5)],1)
    right=graphs([(False,2),(False,2),(True,4),(True,5)],1)
    a,b=traces(left,8),traces(right,8)
    assert a[:-1]==b[:-1] and a[-1]-b[-1]==2*12*8*(-2)**7
    print("four slots, one isolate, order",left[0],"trace difference at 8",a[-1]-b[-1])


if __name__=="__main__":
    assert __debug__
    check_swaps()
    check_weights()
    print("PASS")
