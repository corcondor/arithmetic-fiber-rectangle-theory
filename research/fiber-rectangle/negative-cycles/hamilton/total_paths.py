"""Finite identities behind totals.tex. Standard library, Python 3.10+."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations
from math import comb, factorial

if not __debug__:
    raise RuntimeError("Run with assertions")


def edge(a,b):
    return (a,b) if a<b else (b,a)


def ff(n,k):
    return factorial(n)//factorial(n-k)


def size(n,k):
    return comb(n,k)*factorial(k-1)//2


def paths(E):
    # Return endpoints of all path components or None when a cycle or
    # a vertex of degree larger than two occurs. No isolated labels listed.
    adj={}
    for i,j in E:
        adj.setdefault(i,[]).append(j)
        adj.setdefault(j,[]).append(i)
    if any(len(row)>2 for row in adj.values()):
        return None
    seen=set()
    ends=[]
    for s,a in adj.items():
        if len(a)==2 or s in seen:
            continue
        v=s
        while True:
            seen.add(v)
            new=[j for j in adj[v] if j not in seen]
            if not new:
                break
            v=new[0]
        ends.append((s,v))
    if len(seen)!=len(adj):
        return None
    return ends


def sub(E):
    for j in range(len(E)+1):
        yield from combinations(E,j)


def moment(n,L,ends,z):
    # Fewer than n-1 chosen edges on the n positions outside the apex.
    deg=Counter(v for e in L for v in e)
    w=[F(z[i]+z[j],2) for i,j in ends]
    w.extend(F(z[i]) for i in range(n) if not deg[i])
    assert len(w)==n-len(L) and len(w)>=2
    return (sum(w)**2-sum(q*q for q in w))/ff(len(w),2)


def endpoint_test(n):
    # Every subset of the graph on n labels, with all endpoint sign vectors.
    E=list(combinations(range(n),2))
    perms=list(permutations(range(n)))
    seq=[frozenset(edge(i,j) for i,j in zip(v,v[1:])) for v in perms]
    checked=0
    for L in sub(E):
        if len(L)>=n-1:
            continue
        end=paths(L)
        fixed=set(L)
        f=[(v[0],v[-1]) for v,g in zip(perms,seq) if fixed<=g]
        if end is None:
            assert not f
            continue
        assert len(f)==(1<<len(end))*factorial(n-len(L))
        for m in range(1<<(n-1)):
            z=[1-2*((m>>i)&1) for i in range(n)]
            raw=sum(z[s]*z[t] for s,t in f)
            assert moment(n,L,end,z)==F(raw,len(f))
            checked+=1
    print("apex endpoints",n,"checks",checked)


def polynomial_test(n):
    # Subset transform for the signed tour sum, compared with all raw signs.
    E=list(combinations(range(n),2))
    nums={e:i for i,e in enumerate(E)}
    words=[]
    for v in permutations(range(1,n)):
        if v[0]<v[-1]:
            q=(0,)+v+(0,)
            words.append(sum(1<<nums[edge(i,j)] for i,j in zip(q,q[1:])))
    H=len(words)
    assert H==size(n,n)
    coef=[0]*(1<<len(E))
    for mask in range(len(coef)):
        j=mask.bit_count()
        if j>=n:
            continue
        L=tuple(e for i,e in enumerate(E) if mask>>i&1)
        a=paths(L)
        if a is None:
            continue
        # H times the Gamma(n,1) average of a path forest monomial.
        x=H*((-2)**j)*(1<<len(a))
        coef[mask],rem=divmod(x,ff(n-1,j))
        assert rem==0
    for w in words:
        coef[w]+=(-2)**n
    for i in range(len(E)):
        for m in range(len(coef)):
            if (m>>i)&1:
                coef[m]+=coef[m^(1<<i)]
    for m,w in enumerate(coef):
        assert sum(1-2*((m&t).bit_count()&1) for t in words)==w
    print("path integral",n,"raw signings",len(coef))


def types2():
    # Generate all possible selected edges in the negative K_{2,b}.
    # Only up to four leaves can occur in a path forest or a cycle.
    tab=Counter()
    for h in range(1,5):
        E=[(i,j) for i in range(2) for j in range(2,2+h)]
        for L in sub(E):
            if len(L)>4 or len({j for i,j in L})!=h:
                continue
            P=paths(L)
            if P is None:
                if h==2 and len(L)==4:
                    tab[h,4,0]+=1
                continue
            tab[h,len(L),len(P)]+=1
    return tab


def pair_star(n,k,tab):
    b=n//2-1
    value=0
    for (h,j,r),cnt in tab.items():
        if j+r>k:
            continue
        if r:
            c=2**(r-1)*comb(n-j-r,k-j-r)*factorial(k-j-1)
        else:
            c=int(k==4)
        value+=(-1)**(j+1)*2**(j-1)*comb(b,h)*cnt*c
    return value


def one_star(n,k):
    # Half star followed by negation.
    b=n//2-1
    a=(size(n,k)*k*2*b*(n-1-b))
    x,rem=divmod(a,n*(n-1)*(n-2))
    assert rem==0
    return x if not k&1 else size(n,k)-x


def direct(n,k,E):
    val=0
    for A in combinations(range(n),k):
        for w in permutations(A[1:]):
            if w[0]<w[-1]:
                q=A[:1]+w+A[:1]
                val+=sum(edge(i,j) in E for i,j in zip(q,q[1:]))%2
    return val



def chord_mean(n,k,w):
    # Other positions have signed sum one. The two ends of a specified
    # extra edge have average sign w relative to the center.
    if k==3:
        return F(n-3+(2*w*w-1),n-2)
    beta=F((1-2*w)**2-(n-3),(n-3)*(n-4))
    return (n-k+F(2*w*(1-2*w),n-3)+(k-4)*beta)/(n-2)


def runner(n):
    tab={}
    for w in (-1,0,1):
        diff=F(0)
        for k in range(3,n+1):
            a=chord_mean(n,k,w)
            change=F(2*k*size(n,k),n*(n-1))*a
            assert change.denominator==1
            diff+=(-1)**(k+1)*change
            if n<=8:
                sigma=[-1]*(n//2-1)+[1]*(n//2)
                i,j=next((i,j) for i,j in combinations(range(n-1),2)
                         if sigma[i]+sigma[j]==2*w)
                core={(i,n-1) for i,x in enumerate(sigma) if x==-1}
                modified=core|{(i,j)}
                assert direct(n,k,modified)-direct(n,k,core)==change
        tab[w]=diff
    step=sum((-1)**k*F(4*k*size(n,k),n*(n-1)*(n-2)) for k in range(3,n+1))
    # step is the loss in going from signed endpoint sum one to three.
    assert tab[0]==step
    if n>=8:
        assert tab[-1]<min(step,tab[0],tab[1])
        assert tab[-1]>0
    if n<=18:
        print("all losses",n,"chord,split,outside,smaller star",tab[-1],tab[0],tab[1],step)
    assert chord_mean(n,n,-1)==F(6-n,(n-2)*(n-3))


def crossover():
    tab=types2()
    assert F(27,10)<sum(F(1,factorial(i)) for i in range(6))
    assert F(1)-F(1,6)-F(7,40) > (F(68,25)*F(10,3)-F(27,10)*F(11,12))/11
    print("two-center path terms",sorted(tab.items()))
    for n in range(4,42,2):
        x,y=0,0
        for k in range(3,n+1):
            p=pair_star(n,k,tab)
            s=one_star(n,k)
            if n>=6:
                r=n-k
                h=(F(1) if k==3 else
                   F(1,3)-F(2,3*(n-3)) if k==4 else
                   F(3*k+5-4*n,(k-1)*(n-3)*(n-5)))
                mu=(r*(r-1)-F(2*k*r,n-3)+k*(k-1)*h)/(n*(n-1))
                assert 1-F(2*p,size(n,k))==mu,(n,k,mu,1-F(2*p,size(n,k)))
                assert 1-F(2*s,size(n,k))==(-1)**k*F(r-1,n-1)
                assert h>=F(3*k+5-4*n,(k-1)*(n-3)*(n-5))
            if n<=8:
                assert direct(n,k,{(i,j) for i in (0,1) for j in range(2,n//2+1)})==p
                E=set(combinations(range(n),2))-{(0,i) for i in range(1,n//2)}
                assert direct(n,k,E)==s
            x+=p
            y+=s
        if n<=20:
            print("n",n,"pair",x,"negated star",y,"difference",y-x)
        if n>=14:
            assert y>x


if __name__=="__main__":
    for n in range(3,7):
        polynomial_test(n)
    for n in range(3,6):
        endpoint_test(n)
    crossover()
    for n in range(6,62,2):
        runner(n)
