"""Certificate for nine.pdf. Python 3.10+, standard library and adjacent ten.py.
The only floating operations propose tangents or a bracket. Every inequality
used to certify an interval is evaluated with rational endpoints.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import exp, expm1, factorial, log

from ten import L, R, exponential, endpoints, sets, graph

if not __debug__:
    raise RuntimeError("Run without -O")

D = F("8.999")
A = F(".16")
B = F(".004")
CUT = F(".05")
# lo, hi, step, t, u, v, k, q, deficit, local restrictions
DATA = [
    (".002", ".018", ".001", "9.13", "3.75", "15", 2, ".088", B, True),
    (".018", ".05", ".002", "9.34", "2.55", "5.5", 3, ".085", B, True),
    (".05", ".05", ".001", "9.57", "2.02", "6.94", 3, ".063", F(0), False),
    (".05", ".105", ".003", "9.95", "1.61", "2.93", 4, ".072", F(0), True),
    (".105", ".16", ".003", "10.625", "1.192", "2.122", 4, ".04925", F(0), True)
]


def poisson_maximum(k,u,v,r):
    # B(x)=sum a_j x^j/j!, with an exponential tail.
    def g(j):
        return u**(-j)*v**(-max(k-j,0))
    def a(j):
        return g(j)+r*g(j+1)+(r*r*g(j+2)/2 if j else 0)
    c = 1+r/u+(r/u)**2/2
    assert a(k)==c/u**k and u>1
    direction = [a(j+1)-a(j) for j in range(k+1)]
    if all(d<=0 for d in direction):
        return a(0)
    assert direction[0]>0
    pivot = next(j for j,d in enumerate(direction) if d<0)
    assert all(d<=0 for d in direction[pivot:])
    coeff = [a(j)-c/u**j for j in range(k)]
    deriv = [a(j+1)-a(j)-c*(1/u-1)/u**j for j in range(k)]

    def total(poly,x):
        return sum(z*x**j/factorial(j) for j,z in enumerate(poly))
    def slope(x):
        U,V = exponential(x/u)
        a0 = total(deriv,x)
        return a0+c*(1/u-1)*V, a0+c*(1/u-1)*U

    # The derivative has just one sign change. Find it, then
    # bound B(x) exp(-x) by B(hi) exp(-lo) across the bracket.
    lo,hi = 0.,15.
    for _ in range(36):
        m=(lo+hi)/2
        if sum(float(z)*m**j/factorial(j) for j,z in enumerate(deriv)) + (
                float(c*(1/u-1))*exp(m/float(u))) > 0:
            lo=m
        else:
            hi=m
    q = F(round(10**7*lo),10**7)
    lo,hi = max(F(0),q-F(1,10**6)),q+F(1,10**6)
    assert slope(lo)[0]>0 and slope(hi)[1]<0
    return (total(coeff,hi)+c*exponential(hi/u)[1])/exponential(lo)[0]


def point(x,t,u,q,b,local,mlog):
    T,U,Q,X,C,M=map(float,(t,u,q,x,b,mlog))
    lo,hi = 0.,1.
    for _ in range(32):
        r = (lo+hi)/2
        i = X*r
        z = 1-2*X-i+C
        w = T*U*i
        m = T*(X+(U-1)*i)
        a = expm1(w)-w/2
        slope = (log((X-i)*z/(i*Q))+T*(i-X)
                 + Q*T*(U-1)*(exp(m)-int(local))
                 - (log(1+T*Q) if local else 0) + M
                 -log(a)+(X-i)*T*U*(exp(w)-.5)/a)
        if slope>0:
            lo=r
        else:
            hi=r
    return x*F(round(10**8*(lo+hi)/2),10**8)


def certify_node(x,t,u,v,k,q,b,local,cap):
    i = point(x,t,u,q,b,local,L(cap))
    assert 0<i<x
    j=x-i
    y=x+i-b
    z=1-x-y
    m=t*(x+(u-1)*i)
    w=t*u*i
    gm,gM=exponential(m)
    gw,gW=exponential(w)
    al,ah=gw-1-w/2,gW-1-w/2
    assert al>0
    defic = sum((k-a)*D**a/factorial(a) for a in range(k))/exponential(D)[0]
    # This formula extends smoothly past y=0, even though negative
    # cardinalities do not correspond to any graph.
    h = -sum(p*L(p) for p in (i,j,z))
    val=(h-t*x*(1-x)-t*i*i/2-t*i*j
         +(t-D+D*R(D/t))/2+defic*R(v)
         -y*(1+(L(q) if y>=0 else R(q)))+q*(gM-1-int(local)*m)
         +j*R(1+t*q*int(local))+i*R(cap)+j*R(ah))
    slope0 = L(j*z/(i*q))+t*(i-x)+q*t*(u-1)*(gm-int(local))
    slope1 = R(j*z/(i*q))+t*(i-x)+q*t*(u-1)*(gM-int(local))
    low=(slope0-R(1+t*q*int(local))+L(cap)-R(ah)
         +j*t*u*(gw-F(1,2))/ah)
    high=(slope1-L(1+t*q*int(local))+R(cap)-L(al)
          +j*t*u*(gW-F(1,2))/al)
    assert low<=high
    return val+max(F(0),-i*low,j*high)


def expansion():
    assert CUT*2 < A
    for row in DATA:
        lo,hi,step,t,u,v,k,q,b = map(F,row[:-1])
        local = row[-1]
        k=int(k)
        assert t>=D and u>1 and v>1 and q<1-3*hi
        # Strict concavity in i for every x in the interval.
        assert q*(t*(u-1))**2*exponential(t*u*hi)[1] < 4/hi+t
        cap=poisson_maximum(k,u,v,t*u*q*int(local))
        nodes=[]
        x=lo
        while True:
            val=certify_node(x,t,u,v,k,q,b,local,cap)
            nodes.append(val)
            if x==hi:
                break
            x=min(hi,x+step)
        mx=max(nodes)
        err=(1/lo+9/(1-3*hi))*step*step/8 if hi>lo else F(0)
        print("x",lo,hi,"nodes",len(nodes),"cap ceiling millionths",
              -int((-cap*10**6)//1),"maximum ceiling millionths",
              -int((-mx*10**6)//1),"interpolation ceiling millionths",
              -int((-err*10**6)//1))
        assert mx+err < -F(1,2000)


def tail(t,k):
    a,b=exponential(t)
    small=sum(t**j/factorial(j) for j in range(k))
    return 1-small/a,1-small/b


def margins():
    results=[]
    for j in range(900,1000):
        c=F(j,100)
        z=A*c/2
        h=(1-z)*z**9/(1-z**9)
        f=weights(z,h)
        assert f[:10]==[0]*10 and f[18]==1
        assert all(0<=x<=y<=1 for x,y in zip(f,f[1:]))
        assert all(z*f[k]-f[k-1]==h for k in range(10,19))
        assert sum(z**(k-10)*(z*f[k]-f[k-1]) for k in range(10,19)) == z**9
        assert 2*h+1-z < 1
        results.append(h*tail(D,10)[0]-(h+1-z)*tail(c+F(1,100),17)[1]-z*B)
    print("degree intervals",len(results),"minimum margin floor millionths",
          int((min(results)*10**6)//1))
    assert min(results)>=F(142,10**6)


def weights(z,h):
    f=[F(0)]*10
    for _ in range(9):
        f.append((h+f[-1])/z)
    return f


def rotation_checks():
    for n in range(3,7):
        red=[(v,(v+1)%n) for v in range(n)]
        cy=graph(n,red)
        extra=[(i,j) for i,j in sets(n) if not cy[i]>>j&1]
        total=0
        for mask in range(1<<len(extra)):
            a=graph(n,red+[e for j,e in enumerate(extra) if mask>>j&1])
            unions={0}
            for step in (1,-1):
                for v in range(n):
                    path=tuple((v+i*step)%n for i in range(n))
                    T=endpoints(path,a)
                    unions|={U|T for U in unions}
            for U in sorted(unions-{0}):
                outside=isolated=double=0
                for v in range(n):
                    double+=int(cy[v]&U==cy[v])
                    if U>>v&1:
                        outside|=a[v]
                        isolated+=int(not cy[v]&U)
                assert (outside&~U).bit_count()+double<=U.bit_count()+isolated
                total+=1
        print("two-neighbor inequality n",n,"unions",total)


def minimal_checks():
    # All labeled graphs of order at most five, including disconnected ones.
    for n in range(2,6):
        edges=sets(n)
        cases=tests=0
        for mask in range(1<<len(edges)):
            a=graph(n,[e for j,e in enumerate(edges) if mask>>j&1])
            score={0:0}
            independent=[0]
            for U in range(1,1<<n):
                if all(not (a[v]&U) for v in range(n) if U>>v&1):
                    independent.append(U)
                subsets=[s for s in independent if (s&U)==s]
                largest=max(s.bit_count() for s in subsets)
                nbr=[a[v]&U for v in range(n) if not (U>>v&1) and a[v]&U]
                score[U]=U.bit_count()+largest-len(nbr)
                if any(score[U^(1<<v)]>=score[U] for v in range(n) if U>>v&1):
                    continue
                cases+=1
                for I in subsets:
                    if I.bit_count()!=largest:
                        continue
                    tests+=1
                    J=[v for v in range(n) if U>>v&1 and not I>>v&1]
                    assert all(a[v]&I for v in J)
                    for v in range(n):
                        if U>>v&1:
                            k=nbr.count(1<<v)
                            assert k<=2 and (k<2 or (v not in J and a[v]&U))
                            group=[w for w in J if a[w]&I==1<<v]
                            assert all(a[i]>>j&1 for i,j in combinations(group,2))
        print("minimal deletion test n",n,"sets",cases,"maximum sets tested",tests)


def row_check(i,j,y):
    # Cap ordinary rows at two slots. Enumerate every ordered row and its
    # targets directly, then count the same assignments by occupied boxes.
    u=F(3,2)
    v=F(5,2)
    def g(k):
        return u**(-k)*v**(-max(0,3-k))
    def rows(size):
        return [(a,) for a in range(size)]+list(product(range(size),repeat=2))
    weights=Counter()
    on_i=rows(i)
    on_u=rows(i+j)
    for data in product(*([on_i]*j+[on_u]*y)):
        ordinary=[0]*i
        single=[0]*(i+j)
        w=F(1)
        for a,row in enumerate(data):
            if a<j or len(row)==2:
                w/=2  # J pays 1/2 for length one, both pay 1/2! for two.
            for z in row:
                if z<i:
                    w*=u
                if a>=j and len(row)==1:
                    single[z]+=1
                elif z<i:
                    ordinary[z]+=1
        if any(k>1 for k in single[i:]):
            continue
        if any(single[z]>2 or (single[z]==2 and not ordinary[z]) for z in range(i)):
            continue
        for z in range(i):
            w*=g(single[z]+ordinary[z])
        weights[sum(single),sum(ordinary)]+=w

    # [q^h z^p] of the private Y factors and I allocations.
    def multiply(f,h):
        ans=Counter()
        for (s,r),a in f.items():
            for (l,t),b in h.items():
                if s+l<=y and r+t<=2*(y+j):
                    ans[s+l,r+t]+=a*b
        return ans
    boxes={(0,0):F(1)}
    for _ in range(j):
        boxes=multiply(boxes,{(0,0):F(1),(1,0):F(1)})
    local={(h,p):g(p+h)*u**h/factorial(h)/factorial(p)
           for h in range(3) for p in range(2*(y+j)+1) if h!=2 or p}
    for _ in range(i):
        boxes=multiply(boxes,local)
    got=Counter()
    for h in range(y+1):
        ordinary_rows={(0,0):F(1)}
        for _ in range(j):
            ordinary_rows=multiply(ordinary_rows,{(0,1):i*u/2,(0,2):(i*u)**2/2})
        for _ in range(y-h):
            ordinary_rows=multiply(ordinary_rows,
                    {(0,0):F(j*j,2),(0,1):i*j*u,(0,2):(i*u)**2/2})
        for (_,p),a in ordinary_rows.items():
            got[h,p]+=(a*factorial(y)/factorial(y-h)
                       *boxes[h,p]*factorial(p)/i**p)
    assert got==weights
    return len(weights)


def reverse_check():
    # Exhaust conditional odds on every three-state assignment on four
    # vertices with a marked missing pair. Use a short increasing schedule
    # to exercise all possible changes of the rates even on this tiny host.
    edges=sets(4)
    w=[F(1,7),F(1,3),F(1),F(1)]
    t=F(1,50)
    T=None
    count=0
    for p in (F(1,5),F(1,2),F(4,5)):
        def mass(code):
            dc=[0]*4
            rd=[0]*4
            for (i,j),mode in zip(edges,code):
                for v in (i,j):
                    dc[v]+=int(mode!=0)
                    rd[v]+=int(mode==2)
            val=F(1)
            for (i,j),mode in zip(edges,code):
                if not mode:
                    val*=1-p
                else:
                    rate=t*(w[dc[i]-1]+w[dc[j]-1])
                    val*=p*(rate if mode==1 else 1-rate)
            return val,rd
        for pos,(u,v) in enumerate(edges):
            for states in product(range(3),repeat=len(edges)-1):
                a,rd=mass(states[:pos]+(0,)+states[pos:])
                b,_=mass(states[:pos]+(1,)+states[pos:])
                bound=p*t*(w[rd[u]]+w[rd[v]])*(1-2*t)**4
                assert b>=a*bound/(1-p)
                assert b/(a+b)>=bound
                ratio=b/((a+b)*bound)
                T=ratio if T is None else min(T,ratio)
                count+=1
    print("conditional edge comparisons",count,"minimum exact ratio",T)


if __name__=="__main__":
    expansion()
    margins()
    rotation_checks()
    minimal_checks()
    cases=sum(row_check(i,j,y) for i,j,y in ((1,1,2),(2,1,2),(2,2,1),(3,1,2),(2,0,3)))
    print("box identities by private and ordinary counts",cases)
    reverse_check()
