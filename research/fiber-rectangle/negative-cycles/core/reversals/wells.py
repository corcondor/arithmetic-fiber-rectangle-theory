"""Exhaustive spin and path checks for the two 13-vertex graphs.
Original idea by Yuta Shibahara. Joint research by Yuta Shibahara and AI.
"""
if not __debug__:
    raise RuntimeError("Keep assertions enabled")

from collections import Counter
from itertools import combinations, product, permutations
from math import prod, factorial, gcd, lcm
from fractions import Fraction as Q

def table(sign):
    cols = [s for s in product((-1,1),repeat=4) if prod(s)==sign]+[(-1,)*4]
    return [[0 if i==j else -1 if max(i,j)<4 else 1 if min(i,j)>=4
             else cols[max(i,j)-4][min(i,j)] for j in range(13)] for i in range(13)]

def levels(T):
    edges=[(i,j,T[i][j]) for i,j in combinations(range(len(T)),2)]
    return [-sum(t*(1-2*(((x>>i)^(x>>j))&1)) for i,j,t in edges)
            for x in range(1<<len(T))]

def quotient(E):
    # Split until every vertex in a class has the same flip counts.
    def classify(vals):
        labels={}
        return [labels.setdefault(v,len(labels)) for v in vals]
    nbr = [[x ^ (1<<i) for i in range(13)] for x in range(8192)]
    c = classify(E)
    while True:
        d = classify((c[x],tuple(sorted(c[i] for i in L))) for x,L in enumerate(nbr))
        if c==d:
            break
        c=d
    n=max(c)+1
    rows,diag=[None]*n,[None]*n
    w=Counter(c)
    for i,j in enumerate(c):
        counts=sorted(Counter(c[b] for b in nbr[i]).items())
        if rows[j] is None:
            rows[j],diag[j]=counts,E[i]
        assert rows[j]==counts and E[i]==diag[j]
    assert all(w[i]*v==w[j]*dict(rows[j])[i] for i,r in enumerate(rows) for j,v in r)
    return rows,diag,w

def cycle_counts(T):
    # Pin the least label and count one orientation of every cycle.
    return [sum(prod(T[q[j-1]][q[j]] for j in range(m))<0
                for sub in combinations(range(13),m)
                for p in permutations(sub[1:]) if p[0]<p[-1]
                for q in [(sub[0],)+p]) for m in range(3,7)]

def charge_paths(q):
    # All sequences of charges, with equal weight by orbit-stabilizer.
    vals=Counter(q)
    def orders(cnt,L):
        if len(L)==9:
            yield L
        else:
            for a in cnt:
                if cnt[a]:
                    cnt[a]-=1
                    yield from orders(cnt,L+[a])
                    cnt[a]+=1
    result=Q()
    peaks=Counter()
    for seq in orders(vals,[]):
        costs=[2*(j*(9-j)+sum(seq[:j])) for j in range(1,9)]
        peaks[max(costs)]+=1
        result += Q(prod(2*j*(9-j) for j in range(1,9)),prod(costs))
    n=sum(peaks.values())
    assert n*prod(factorial(v) for v in vals.values())==factorial(9)
    return result/n,sorted(peaks.items())

def barrier(E):
    def search(b):
        prev={i:None for i in range(16) if E[i]==-38}
        queue=list(prev)
        for x in queue:
            if x>=8176 and E[x]==-38:
                path=[x]
                while prev[path[-1]] is not None:
                    path.append(prev[path[-1]])
                return path[::-1],len(prev)
            for j in range(13):
                y=x^(1<<j)
                if E[y]+38<=b and y not in prev:
                    prev[y]=x
                    queue.append(y)
        return [],len(prev)
    old=0
    for height in sorted(set(e+38 for e in E)):
        path,size=search(height)
        if path:
            assert all((i^j).bit_count()==1 for i,j in zip(path,path[1:]))
            return height,old,path,[E[i]+38 for i in path]
        old=size
    raise AssertionError()

def strong(E,order):
    # In the X basis use exact non-degenerate perturbation theory.
    # Equivalently, in the Z basis solve with a Walsh transform.
    def walsh(a):
        n=1
        while n<len(a):
            for i in range(0,len(a),n+n):
                for j in range(i,i+n):
                    a[j],a[j+n]=a[j]+a[j+n],a[j]-a[j+n]
            n*=2
        return a
    # B=A-xD, D=diag(E+38). Keep integer vectors and one common scale per order.
    N=8192
    fac=2*360360
    scales=[1]
    V=[[1]*N]
    eig=[Q(13)]
    for k in range(1,order+1):
        d=lcm(scales[-1],*(eig[j].denominator*scales[k-j] for j in range(1,k)))
        y=[-(e+38)*v*(d//scales[-1]) for e,v in zip(E,V[-1])]
        for j in range(1,k):
            b=eig[j].numerator*(d//(eig[j].denominator*scales[k-j]))
            y=[a-b*w for a,w in zip(y,V[k-j])]
        eig.append(Q(sum(y),N*d))
        y=walsh(y)
        y[0]=0
        for j in range(1,N):
            y[j]*=fac//(2*j.bit_count())
        v=walsh(y)
        b=gcd(d*N*fac,*v)
        scales.append(d*N*fac//b)
        V.append([a//b for a in v])
        assert sum(V[-1])==0
    return eig

def mul(v,w):
    res=[0]*(len(v)+len(w)-1)
    for j,a in enumerate(v):
        for k,b in enumerate(w):
            res[j+k]+=a*b
    return res

def main():
    both=[]
    for p in [1,-1]:
        T=table(p)
        E=levels(T)
        assert min(E)==-38 and E.count(-38)==20
        assert all((a+38)%4==0 for a in E)
        H=Counter((a+38)//4 for a in E)
        rect=sum(T[r][i]*T[s][i]*T[r][j]*T[s][j]<0
                 for r,s in combinations(range(4),2)
                 for i,j in combinations(range(4,13),2))
        cycles=cycle_counts(T)
        assert rect==120 and cycles==[114,944,7260,50296+24*p]
        print("packet",p,"rectangles",rect,"negative cycles",*cycles)
        print("Emin",min(E),"histogram step 4",*[H[j] for j in range(18)])
        h=barrier(E)
        print("minimax, reachable strictly below, witness masks, costs",*h)
        assert h[0]==26+2*p
        hist={tuple(sorted(sum(x*T[i][j] for i,x in enumerate(s)) for j in range(4,13)))
              for s in product((-1,1),repeat=4) if sum(s)==0}
        assert len(hist)==1
        q=next(iter(hist))
        d,peaks=charge_paths(q)
        print("charges",*q,"Q2,Q4",sum(x*x for x in q),sum(x**4 for x in q))
        print("peak: paths, grouped by equal charges",peaks)
        print("gamma/A",d)
        assert peaks[0][0]==28+4*p
        energies=strong(E,9)
        print("largest eigenvalue A-xD through 9",*energies)
        print("equitable classes",len(quotient(E)[0]))
        both.append((H,d,energies))
    (H,d,y),(K,e,z)=both
    assert d/e==Q(48547267998125,46324644585351)
    print("ratio",d/e)
    poly=[H[i]-K[i] for i in range(18)]
    rem=[-1,1,-1,0,5,4,7,1]
    f=[0,0,-2]
    for l in [[-1,1]]*6+[[1,1],[2,1],rem]:
        f=mul(f,l)
    assert f==poly
    print("Delta thermal polynomial",*f)
    def r(x):
        return sum(a*x**j for j,a in enumerate(rem))
    n=10**16
    a=5334233428487191
    assert r(Q(a,n))<0<r(Q(a+1,n))
    # For 0<x<1, -log(x)/4 = atanh((1-x)/(1+x))/2.
    def interval(x):
        t=(1-x)/(1+x)
        b=sum(t**(2*j+1)/(2*(2*j+1)) for j in range(32))
        return b,b+t**65/(130*(1-t*t))
    lo=interval(Q(a+1,n))[0]
    hi=interval(Q(a,n))[1]
    assert Q(1571099764551789,n)<lo<hi<Q(1571099764551790,n)
    print("brackets / 10^16: x",a,a+1,"beta J",1571099764551789,1571099764551790)
    tau=[Q(sum(c*(4*i-38)**j for i,c in enumerate(f)),8192) for j in range(7)]
    print("Delta normalized trace at zero field",*tau)
    assert tau==[0]*6+[-69120]
    h=[b-a for a,b in zip(y,z)]
    print("strong-field Delta e0, coefficient of g^(1-d), d=0..9",*h)
    assert h[:7]==[0]*6+[Q(63,4)]
if __name__=="__main__":
    main()
