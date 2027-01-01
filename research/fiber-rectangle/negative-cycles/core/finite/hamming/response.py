"""Independent examples for §§4-7. Python 3.10+ with assertions."""
from fractions import Fraction as Q
from collections import Counter
from itertools import product, combinations
from math import comb, prod, factorial
from functools import cache

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

def paths(q):
    N = len(q)
    @cache
    def solve(rest):
        n = sum(rest)
        if n == 0:
            return Q(1)
        t = N - n
        S = -sum(c*v for c,v in zip(rest,levels))
        factor = Q(t*n,t*n+S) if t else Q(1)
        return factor*sum(Q(c,n)*solve(rest[:i]+(c-1,)+rest[i+1:])
                          for i,c in enumerate(rest) if c)
    counts = Counter(q)
    levels = sorted(counts)
    assert sum(q) == 0
    return solve(tuple(counts[v] for v in levels))

def response():
    h=4
    cube=list(product((1,-1),repeat=h))
    bal=[s for s in cube if not sum(s)]
    def charge(s,w):
        return sum(i*j for i,j in zip(s,w))
    for eta in (1,-1):
        base=[w for w in cube if prod(w)==eta]+[(-1,)*h]
        values={}
        for w in cube:
            values[w]=sum(paths([charge(s,b) for b in base]+[charge(s,w),-charge(s,w)])
                          for s in bal)/len(bal)
        levels=[values[(-1,)*d+(1,)*(h-d)] for d in range(h//2+1)]
        assert all(v==levels[(h-abs(sum(w)))//2] for w,v in values.items())
        assert levels[0]<levels[1]<levels[2]
        print("eta",eta,"Gamma at distances 0,1,2")
        for v in levels:
            print(v, format(float(v),'.10f'))
        coeff={}
        for k in range(h+1):
            for A in combinations(range(h), k):
                c=sum(v*prod(w[i] for i in A) for w,v in values.items())/len(cube)
                assert c == coeff.setdefault(k,c)
                assert c==0 if k%2 else (-1)**(k//2)*c>0
        M=[coeff[0],-3*coeff[2],coeff[4]]
        assert M[0]>M[1]>M[2]>0 and M[0]*M[2]>M[1]**2
        print("M",*[format(float(x),'.10f') for x in M])
        dd1=(levels[1]-levels[0])/3
        dd2=(levels[2]-levels[1]-dd1)/4
        assert dd1>0 and dd2>0
        print("Newton",float(dd1),float(dd2))
    wts=[prod(Q(t*(9-t),t*(9-t)+q) for t in range(1,8)) for q in (4,-4)]
    assert wts==[Q(1225,6534),Q(81,8)]
    print("two paths",*wts)

def trees():
    for h in (4,6):
        out=0
        checked=0
        for edges in combinations(combinations(range(h),2),h-1):
            vertices={0}
            for _ in range(h):
                for i,j in edges:
                    if i in vertices or j in vertices:
                        vertices.update((i,j))
            if len(vertices)<h:
                continue
            checked+=1
            by_dist={}
            for w in product((1,-1),repeat=h):
                d=sum(w[i]!=w[j] for i,j in edges)
                by_dist.setdefault(d,set()).add(abs(sum(w)))
            ok=all(len(v)==1 for v in by_dist.values())
            assert ok==any(all(i in edge for edge in edges) for i in range(h))
            out+=ok
        assert checked==h**(h-2) and out==h
        print("h",h,"trees",checked,"sufficient",out)
def cyclic(m,q,profile=None):
    """Compute directly on truncated polynomials. The optional polynomial f
    uses coordinates f(j*x)/x instead of the original depth-dependent grid."""
    def mul(a,b):
        return tuple(sum(a[k]*b[n-k] for k in range(n+1)) for n in range(m))
    def sub(a,b):
        return tuple(x-y for x,y in zip(a,b))
    def v(j):
        if profile is not None:
            return tuple(profile.get(n+1,0)*j**(n+1) for n in range(m))
        a=[j]
        for k in range(m-1):
            a.append(sum(a[i]*a[k-i] for i in range(k+1))-(m+1)*a[k])
        return tuple(a)
    pts=[v(j) for j in range(m+1)]
    @cache
    def gap(i,j):
        b=sub(pts[j],pts[i])
        return mul(b,b)
    @cache
    def phi(I):
        if len(I)==2:
            y=(1,)+(0,)*(m-1)
            for _ in range(q):
                y=mul(y,gap(*I))
            return y
        terms=[]
        for k,i in enumerate(I):
            weight=sub(gap(I[k-1],i),gap(i,I[(k+1)%len(I)]))
            terms.append(mul(weight,phi(I[:k]+I[k+1:])))
        return tuple(map(sum,zip(*terms)))
    a=phi(tuple(range(m+1)))
    assert not any(a[:-1])
    return a[-1]



if __name__=="__main__":
    trees()
    response()
    for m in range(1,6):
        v=cyclic(m,2)
        vs=cyclic(m,2,{1:1,2:1,3:2,4:Q(272,33)})
        print("depth",m,"original",v,"modified",vs)
        assert v==[1,-36,1728,144000,35500032][m-1]
        assert vs==(v if m<5 else 0)

# Two independent pairs, with and without a nonconstant background.
def two_pairs():
    cube=list(product((1,-1),repeat=4))
    bal=[s for s in cube if not sum(s)]
    def charge(s,w):
        return sum(i*j for i,j in zip(s,w))
    for eta in (1,-1):
        for generic in (False, True):
            base=[w for w in cube if prod(w)==eta]+[(-1,)*4]
            if generic:
                base += [(1,1,-1,-1),(-1,-1,1,1)]
            lookup={}
            pairs=list(product(cube,repeat=2))
            def value(w,v):
                x=0
                for s in bal:
                    i,j=charge(s,w),charge(s,v)
                    q=tuple(sorted([charge(s,c) for c in base]+[i,-i,j,-j]))
                    if q not in lookup:
                        lookup[q]=paths(q)
                    x+=lookup[q]
                return x/len(bal)
            gamma={(w,v):value(w,v) for w,v in pairs}
            full=sum(prod(w)*prod(v)*gamma[w,v] for w,v in pairs)/len(pairs)
            assert full>0
            print("two pairs",eta,"extra background",generic,"C(V,V)",format(float(full),'.12g'))
            if generic:
                continue
            subsets=[set(A) for n in (0,2,4) for A in combinations(range(4),n)]
            for A,B in product(subsets,repeat=2):
                t=sum(prod(w[i] for i in A)*prod(v[j] for j in B)*gamma[w,v] for w,v in pairs)
                assert t*(-1)**(len(A^B)//2)>0
            print("even boundary pairs checked",len(subsets)**2)

if __name__=="__main__":
    two_pairs()
