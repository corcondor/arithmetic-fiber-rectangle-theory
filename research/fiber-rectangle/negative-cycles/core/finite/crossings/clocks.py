"""A positive two-copy observable for cubic exchange. See clocks.md."""
from itertools import product, combinations
from collections import Counter
from fractions import Fraction as Q
from math import prod
from cubic import b, curve_sets, hamilton, prism, adj, tait, mod


def key(x,y):
    return (0,1,-1)[(y-x)%3]


def discrete(edges,h,copies):
    # Edge variable (replica, clock_1, clock_2).
    # One local pair survives when its replica labels agree.
    a=adj(h,edges)
    nc=copies*9
    pair=[[int(i//9==j//9)*key(i%3,j%3)*key(i//3%3,j//3%3)
           for j in range(nc)] for i in range(nc)]
    z=0
    for f in product(range(nc),repeat=len(edges)):
        val=1
        for i,j,k in a:
            u,v,w=f[i],f[j],f[k]
            val *= pair[u][v]+pair[v][w]+pair[w][u]
            if not val:
                break
        z+=val
    # unused edge labels are free. In expectation each cycle of l edges
    # contributes copies^(1-l), so multiply by copies^h.
    return Q(z*copies**h,nc**len(edges))


def continuous(h,edges):
    freq, weighted=Counter(),Counter()
    nocarry=0
    for _,ls,_,_ in curve_sets(h,edges,True):
        freq[len(ls)]+=1
        weighted[len(ls)]+=prod(b(l)**2 for l in ls)
        nocarry+=int(sum(l.bit_count() for l in ls)==h.bit_count())
    return freq,weighted,nocarry


def val(f):
    assert f
    a,b0=f.numerator,f.denominator
    return (a&-a).bit_length()-(b0&-b0).bit_length()


def evaluate(c,q):
    return sum((x*q**k for k,x in c.items()),Q(0))


def run():
    for l in range(2,101,2):
        assert val(b(l))==l.bit_count()-1
    print("even cycle valuations 2..100 OK")
    # Direct finite-clock sums. No 2-factor search inside discrete().
    for h,es,n in [(2,[(0,1)]*3,1),(2,[(0,1)]*3,2),(4,list(combinations(range(4),2)),1)]:
        obs=discrete(es,h,n)
        f,w,_=continuous(h,es)
        assert obs==Q(evaluate(f,4*n),3**h)
        print("direct clocks h,copies,expectation after scaling",h,n,obs)

    graphs=[('K4',4,list(combinations(range(4),2))),
            ('theta',2,[(0,1)]*3),('K33',6,[(i,j) for i in range(3) for j in range(3,6)]),
            ('Petersen',10,[(i,(i+1)%5) for i in range(5)]+
             [(5+i,5+(i+2)%5) for i in range(5)]+[(i,5+i) for i in range(5)]),
            ('prism3',6,prism(3)),('cube',8,prism(4)),
            ('prism5',10,prism(5)),('prism6',12,prism(6))]
    for name,h,es in graphs:
        f,w,nocarry=continuous(h,es)
        hc=hamilton(h,es)
        assert f[1]==hc and w[1]==hc*b(h)**2
        assert evaluate(f,2)==sum(tait(h,es).values())
        v=evaluate(w,4)/4**h.bit_count()
        assert mod(Q(v),2)==nocarry%2
        if h & (h-1)==0 or (h>4 and not ((h-2)&(h-3)) and name!='theta'):
            assert nocarry==hc
        if h+1 in (3,5,7,11,13):
            p=h+1
            assert mod(Q(p**2*evaluate(w,1)),p)==hc%p
        for k in (1,3,10):
            q=1 << (k+2)
            t=evaluate(w,q)/(q*b(h)**2)
            assert mod(Q(t),1 << k)==hc%(1 << k)
        print(name,"F(z) coeffs",*[f[i] for i in range(1,max(f,default=1)+1)],
              "H",hc,"no-carry",nocarry,"double W(1)",evaluate(w,1))
    print("all Hamilton, Tait and residue checks passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    run()
