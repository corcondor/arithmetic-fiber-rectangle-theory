"""Exact truncated moment checks and inversion. Run in eighth/ with Python 3.10+."""
from math import comb, factorial, prod
from fractions import Fraction as Q
from collections import Counter
from bounds import read

def polynomial(roots,x):
    return Q(prod(r-x for r in roots),prod(roots))

def newton(values):
    out=[]
    while values:
        out.append(values[0])
        values=[b-a for a,b in zip(values,values[1:])]
    return out

def target(j):
    return Q(4**j,factorial(j))

def expect(f,d):
    return sum(target(j)*a for j,a in enumerate(newton([f(i) for i in range(d+1)])))

def measure(nodes):
    def one(a):
        return expect(lambda x: Q(prod(x-r for r in nodes if r!=a),
                                  prod(a-r for r in nodes if r!=a)),len(nodes)-1)
    return [one(a) for a in nodes]

def verify(nodes,mass,d):
    assert min(mass)>=0
    for i in range(d+1):
        assert sum(a*comb(x,i) for x,a in zip(nodes,mass))==target(i)
        for j in range(i+1):
            actual=sum(a*Q(comb(x,k),2**x)*comb(k,j)*comb(x-k,i-j)
                       for x,a in zip(nodes,mass) for k in range(x+1)) if max(nodes)<20 else None
            if actual is not None:
                assert actual==Q(2**i,factorial(j)*factorial(i-j))

def invert(t):
    # Enumerate every nonnegative integral histogram. No input maximum assumed.
    d=len(t)-1
    assert d>0 and t[0]>0
    top=d
    while comb(top+1,d)<=t[d]:
        top+=1
    def step(i,z,tail):
        if i==d:
            a=z[:]
            for k in range(d,-1,-1):
                for j in range(k):
                    a[j]-=comb(k,j)*a[k]
            if min(a)>=0:
                row=a+tail[::-1]
                assert [sum(comb(x,j)*v for x,v in enumerate(row)) for j in range(d+1)]==t
                yield row
            return
        col=[comb(i,j) for j in range(d+1)]
        for h in range(min(a//b for a,b in zip(z,col))+1):
            yield from step(i-1,[a-h*b for a,b in zip(z,col)],tail+[h])
    return list(step(top,t,[]))

def table(name,x,d):
    t=[sum(comb(v,j) for v in x) for j in range(d+1)]
    rows=invert(t)
    counts=sorted(set(a[0] for a in rows))
    assert any(Counter(x)==Counter(dict(enumerate(a))) for a in rows)
    print(name,'totals',*t,'histograms',len(rows),'possible zeros',*counts)
    print('minimum',*min(rows))
    print('maximum',*max(rows))
    return rows

def main():
    lower=[1,3,4,6,7,10,11]
    upper=[2,3,5,6,9,10]
    for roots in [lower,upper]:
        f=lambda x: polynomial(roots,x)
        print('roots',*roots)
        print('Newton coefficients',*newton([f(i) for i in range(len(roots)+1)]))
        ns=[0]+roots
        weights=measure(ns)
        verify(ns,weights,len(roots))
        print('mass',*weights)
        assert weights[0]==expect(f,len(roots))
    nodes=[1,2,3,4,6,8,12]
    weights=measure(nodes)
    verify(nodes,weights,6)
    print('through six without zero',*weights)
    nodes=[0]+upper
    assert expect(lambda x:prod(x-y for y in nodes),7)==1280
    for n in [20,100,1000]:
        w=measure(nodes+[n])
        verify(nodes+[n],w,7)
        assert w[-1]==Q(1280,prod(n-y for y in nodes))
        print('upper approximant',n,'zero mass',w[0])
    data=read()
    e={p:len(u|w) for p,(u,w) in data.items()}
    a=[(p,e[p],e[p+2])for p in e if p+2 in e]
    t=[u+v for p,u,v in a]
    print('pairs',len(t),'good left',sum(u==0 for p,u,v in a),
          'good right',sum(v==0 for p,u,v in a),'both',t.count(0))
    print('two good endpoints at',*[p for p,u,v in a if u+v==0])
    print('lower and upper sums',sum(polynomial(lower,x) for x in t),
          sum(polynomial(upper,x) for x in t))
    table('single',list(e.values()),5)
    for d in [5,6,7]:
        rows=table('paired',t,d)
    assert len(rows)==1 and rows[0][0]==3

if __name__=='__main__':
    main()
