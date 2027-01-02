"""Low-depth spin and ordered-column rank checks. No extra packages."""
from math import comb,factorial
from functools import cache
from fractions import Fraction as Q

if not __debug__:raise RuntimeError('Enable assertions.')
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def mul(a,b):
    return tuple(sum(a[k]*b[i-k]for k in range(i+1))for i in range(4))
@cache
def power(i,j,a):
    if a==0:return(1,0,0,0)
    g=tuple(comb(2*h,h)//(h+1)*(j**(h+1)-i**(h+1))for h in range(4))
    if a==1:return g
    z=power(i,j,a//2)
    z=mul(z,z)
    return z if a%2==0 else mul(z,g)
@cache
def depth(x):return 1 if type(x)==int else depth(x[0])+depth(x[1])
def insert(P,Q,t):
    n=depth(P)
    acc=(0,)*4
    for i in range(depth(Q)):
        c=sub(ev(P,t[i:i+n+1]),ev(P,t[i+1:i+n+2]))
        acc=add(acc,mul(c,ev(Q,t[:i+1]+t[i+n+1:])))
    return acc
@cache
def ev(F,t):
    assert len(t)==depth(F)+1
    if type(F)==int:return power(t[0],t[1],F)
    P,Q=F
    m,n=depth(P),depth(Q)
    v=sub(mul(ev(Q,t[:n+1]),ev(P,t[n:])),mul(ev(P,t[:m+1]),ev(Q,t[m:])))
    return add(v,sub(insert(P,Q,t),insert(Q,P,t)))
@cache
def L(f):
    r=depth(f)
    u=ev(f,tuple(range(r+1)))
    assert not any(u[:r-1])
    return u[r-1]

def words(f):
    if type(f)==int:
        yield 1,(f,)
        return
    for s,a in words(f[0]):
        for t,b in words(f[1]):
            yield s*t,a+b
            yield -s*t,b+a

def cut(t,j,e):
    z=1
    for u in t[:-1]:
        if e+j<=u:return 0
        z*=comb(u,j)-comb(u,e)+int(u==e)
        e+=j-u
    assert e==t[-1]
    return z

def pair(f,D,j):
    e=D-(depth(f)-1)*j
    assert e>=2 and e!=j
    return sum(s*cut(t,j,e)for s,t in words(f))
def labels(r,d):
    return [j for j in range(2,2+(2*r+d-2)//(r-1),2)if 2*r+d-(r-1)*j!=j and 2*r+d-(r-1)*j>=2]

def rows(r,d):
    D=2*r+d
    if r==4:return [(2,(2,(2,d+2))),(2,(2,(4,d)))]
    if r==3:
        z=[(2,(2,d+2))]
        for p in (4,6):
            q=D-2-p
            if q>=2:z+=[(p,(2,q)),(q,(2,p))]
        return z
    raise ValueError(r)

def det(x):
    if len(x)==1:return x[0][0]
    return sum((-1)**i*z*det([r[:i]+r[i+1:]for r in x[1:]])for i,z in enumerate(x[0])if z)
def rank(M):
    a=[[Q(t)for t in r]for r in M]
    n=0
    for i in range(len(a[0])):
        p=next((j for j in range(n,len(a))if a[j][i]),None)
        if p is None:continue
        a[p],a[n]=a[n],a[p]
        for j in range(n+1,len(a)):
            if a[j][i]:
                u=a[j][i]/a[n][i]
                a[j]=[x-u*y for x,y in zip(a[j],a[n])]
        n+=1
    return n

def table(r,d,full=False):
    D=2*r+d
    z=rows(r,d)
    if full:
        if r==3:z=[(i,(j,D-i-j))for i in range(2,D-3,2) for j in range(2,D-i-1,2)]
        if r==4:z=[(i,(j,(k,D-i-j-k)))for i in range(2,D-5,2) for j in range(2,D-i-3,2)for k in range(2,D-i-j-1,2)]
    J=labels(r,d)
    M=[[pair(f,D,j)for j in J]+[L(f)]for f in z]
    return J,M


@cache
def selected(f,d,b,t):
    if type(f)==int:
        if f>=d-2 and t[1]-t[0]!=b:return (0,)*4
        return power(t[0],t[1],f)
    p,q=f
    m,n=depth(p),depth(q)
    def I(x,y):
        acc=(0,)*4
        k=depth(x)
        for i in range(depth(y)):
            v=sub(selected(x,d,b,t[i:i+k+1]),selected(x,d,b,t[i+1:i+k+2]))
            acc=add(acc,mul(v,selected(y,d,b,t[:i+1]+t[i+k+1:])))
        return acc
    v=sub(mul(selected(q,d,b,t[:n+1]),selected(p,d,b,t[n:])),mul(selected(p,d,b,t[:m+1]),selected(q,d,b,t[m:])))
    return add(v,sub(I(p,q),I(q,p)))

def special(r,d):
    assert d>=32 and d%2==0
    y=rows(r,d)
    t=tuple(range(r+1))
    a=[]
    J=[2]
    if r==3:
        j=(d+4)//4*2
        J=[2,4,6,j]
    D=d+2*r
    for f in y:
        c=[pair(f,D,k)for k in J]
        if r==3:
            c[-1]=Q(c[-1]*d*(d-1)*(d-j+1)*(d-j+2),comb(d,j))
            assert c[-1].denominator==1
        assert not any(pair(f,D,x)for x in labels(r,d) if x not in J)
        v=[selected(f,d,b,t)[r-1]for b in range(1,r+1)]
        assert sum(v)==L(f)
        a.append(c+v)
    return [Q(det([z[:-r]+[z[i-r]]for z in a]),(i+1)**d)for i in range(r)]

def interpolation(v,o,t):
    # Q[d] on o,o+t,...
    z=[Q(0)]*len(v)
    u=[Q(1)]
    for i in range(len(z)):
        for j,c in enumerate(u):
            z[j]+=Q(v[0]*c,t**i*factorial(i))
        u=[x-(o+i*t)*y for x,y in zip([0]+u,u+[0])]
        v=[y-x for x,y in zip(v,v[1:])]
    while z and z[-1]==0:z.pop()
    return z

def go(r,o,t,k):
    B=[special(r,o+i*t)for i in range(k+3)]
    C=[interpolation(list(v),o,t)for v in zip(*B)]
    assert max(map(len,C))<=k+1
    sign=1 if C[-1][-1]>0 else -1
    print('r',r,'base',o,'degrees',[len(u)-1 for u in C], 'sign',sign)
    def value(p,d):
        return sum(v*d**i for i,v in enumerate(p))
    for a in range(o,801,t):
        q=[sign*sum(v*comb(i,j)*a**(i-j)for i,v in enumerate(C[-1])if i>=j)for j in range(len(C[-1]))]
        if q[0]<=0 or min(q)<0:continue
        if (a+t)**k*(r-1)**t>r**t*a**k:continue
        if sum(value(list(map(abs,p)),a)*b**a for b,p in enumerate(C[:-1],1))<q[0]*r**a:break
    else:raise RuntimeError('increase cutoff')
    print('dominance begins at',a)
    for d in range(o,a+t,t):
        v=special(r,d)
        assert v==[value(p,d) for p in C]
        assert sign*sum(x*b**d for b,x in enumerate(v,1))>0
    return a
if __name__=='__main__':
    assert L((2,(2,4)))==1728 and L((2,(2,(2,4))))==144000
    for r,o,t,k in ((3,32,4,30),(3,34,4,30),(4,32,2,5)):go(r,o,t,k)
    for r in (3,4):
        for d in range(2,32,2):
            J,M=table(r,d)
            if (r,d) in [(4,4),(4,6)]:J,M=table(r,d,True)
            z=rank(M)-rank([x[:-1]for x in M])
            assert z==int(d>=(6 if r==3 else 4))
            print('early',r,d,'added rank',z)
