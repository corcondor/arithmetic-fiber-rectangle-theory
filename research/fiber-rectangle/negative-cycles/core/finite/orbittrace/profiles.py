"""Global residue constraints on the component through the formal orbit."""
from fields import tests, labels, polys, poly
from build import run
from collections import Counter
from sympy import primerange
from itertools import product


def aggregate(p,lines):
    N=min(7,p//2)
    vals=[]
    for f,h,Y,add in labels(p,lines,N+4):
        d=f.degree()
        def trace(g):
            a=g
            for _ in range(1,d):
                a=(a**p+g)%f
            assert a.degree()<=0
            return int(a[0])
        w1,w3,a,b=Y[-4:]
        assert (5*w1*(Y[1]-b-4*a)+192*w3)%f==0
        if add:
            vals.append(tuple(trace(y) for y in Y[:N]))
    assert sum(t[0] for t in vals)*5%p==(-66*(p//6))%p
    return vals


def patterns(p,N):
    # For k>=2: main term -c_k, remaining terms have sum c_k.
    c=[1]
    for j in range(1,N+1):c.append((-j*(2*j-1)*c[-1]-sum(c[i]*c[j-i] for i in range(1,j)))%p)
    T=[z for z in range(p) if not (1250*z*z-9375*z+14553)%p]
    assert len(T) in (0,2)
    n=p//6
    m=pow(5,-1,p)
    if T:
        for i,j in product(range(n+1),repeat=2):
            yield (i,j),tuple((c[k]+(12*k-18*m)*(i*pow(T[0],k-1,p)+j*pow(T[1],k-1,p)))%p for k in range(2,N+1))
    else:
        v=[2,9375*pow(1250,-1,p)%p]
        for k in range(2,N):v.append((9375*v[-1]-14553*v[-2])*pow(1250,-1,p)%p)
        for i in range(n+1): yield (i,i),tuple((c[k]+(12*k-18*m)*i*v[k-1])%p for k in range(2,N+1))
def possibilities(p,vals,patterns=patterns):
    # Ignore the origin constraint, specialize only k>=2.
    N=len(vals[0])
    targets=list(patterns(p,N))
    total=tuple(sum(x[j] for x in vals)%p for j in range(1,N))
    assert total==targets[-1][1]
    # exact meet in the middle. The profiles here are in the prime field.
    def allsub(rows):
        a=[(0,)*(N-1)]
        for row in rows:
            a+=[tuple((x+y)%p for x,y in zip(row[1:],v)) for v in a]
        return a
    k=min(len(vals),int((len(vals)+len(targets).bit_length())/2))
    L=allsub(vals[:k]);R=allsub(vals[k:])
    # Count surviving choices without conflating coincident partial profiles.
    count=[]
    for t in range(1,N):
        Lc=Counter(row[:t] for row in L)
        Rc=Counter(row[:t] for row in R)
        a=sum(n*Lc[tuple((x-y)%p for x,y in zip(h,v))] for _,h in targets for v,n in Rc.items())
        count.append(a)
        if a==1:break
    return count

if __name__=="__main__":
    primes=[p for p in primerange(13,258) if p%6==1]
    z=iter(run("moments",(row for p in primes for row in tests(p))))
    print("p orbits counts after T4, then T6, ..., stopping at uniqueness")
    for p in primes:
        a=aggregate(p,z)
        c=possibilities(p,a)
        assert (c[-1]==2 if p in (37,79) else c[-1]==1)
        print(p,len(a),*c,flush=True)
    assert next(z,None) is None
