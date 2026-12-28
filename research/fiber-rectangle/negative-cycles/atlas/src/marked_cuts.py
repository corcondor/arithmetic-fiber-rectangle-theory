"""Reconstruction from the two specified Walsh layers with extra clique flips.

Independent signed-cycle subset DP, ordinary integer sums over matchings,
and exact Gaussian elimination. No numerical tolerance is used.
"""
from argparse import ArgumentParser
from functools import cache
from fractions import Fraction as Fr
from itertools import combinations, product, permutations
from math import comb, factorial, prod, perm
from random import Random

from markers import edges, walsh, quotient, extract, invert
from cover import direct

if not __debug__:
    raise RuntimeError("run without -O")


def bits(s):
    return [i for i in range(s.bit_length()) if s>>i&1]


def power(s):
    s0=s
    yield s
    while s:
        s=(s-1)&s0
        yield s


def sub(s,t):
    return (sum(1<<i for i in v) for v in combinations(bits(s),t))


def sign(x,s):
    return 1-2*((x&s).bit_count()%2)


@cache
def matches(s):
    if not s:
        return ((),)
    a=s&-s
    return tuple((a+b,)+M for i in bits(s-a) for b in [1<<i]
                 for M in matches(s-a-b))


def conn(F,M):
    v=F[0]
    for _ in range(len(M)+1):
        old=v
        for e in F+M:
            if v&e:
                v|=e
        if v==old:
            break
    return int(v==sum(F))


def internal(F,I):
    return sum(e&I==e for e in F)


def clique(F,I):
    return (-1)**internal(F,I)


def cut(F,I):
    return int(all(not (e&I) or e&I==e for e in F))


def kernel(d,p,s):
    if not p:
        return Fr(2**(d-1)*factorial(d-1))
    return Fr(2**(d-1)*factorial(p-1)*factorial(d-p-1)*s*comb(2*s,s),4**s)


def reduce_rows(rows,b,cols):
    # Solve even when the generating set has linear dependencies.
    piv={}
    for row,y in zip(rows,b,strict=True):
        q=list(map(Fr,row))+[Fr(y)]
        for j in range(cols):
            if not q[j]:
                continue
            if j not in piv:
                piv[j]=[u/q[j] for u in q]
                break
            q=[a-q[j]*z for a,z in zip(q,piv[j])]
        else:
            assert not q[-1]
    x=[Fr(0)]*cols
    for j in sorted(piv,reverse=True):
        x[j]=piv[j][-1]-sum(a*b for a,b in zip(piv[j][:-1],x))
    return x,len(piv)


def transform_check(quick):
    for d in range(1,5 if quick else 6):
        S=(1<<(2*d))-1
        V=matches(S)
        F=V[0]
        W=[M for M in V if conn(F,M)]
        assert len(W)==2**(d-1)*factorial(d-1)
        for I in power(S):
            if I.bit_count()>d:
                continue
            p,r=divmod(I.bit_count(),2)
            if not r:
                assert sum(cut(M,I) for M in W)==kernel(d,p,p-internal(F,I))
            assert clique(F,I)==sum((-2)**(J.bit_count()//2)*cut(F,J)
                                     for J in power(I) if J.bit_count()%2==0)
        print("connectivity",d,len(V),len(W),flush=True)
    for d in range(2,41 if quick else 101):
        for p in range(1,d//2+1):
            high=sum((-1)**s*comb(p,s)*kernel(d,p,s) for s in range(p+1))
            assert high<0
    print("triangular diagonals",40 if quick else 100,flush=True)


def assign(M,X):
    # Unmarked paths with distinct exterior vertices.
    return sum(prod(sign(x,e) for e,x in zip(M,row))
               for row in permutations(X,len(M)))


def mark(e,x,y):
    i,j=bits(e)
    return sign(x,1<<i)*sign(y,1<<j)+sign(x,1<<j)*sign(y,1<<i)


def raw(M,X,A):
    v=0
    for (i,j),a in A.items():
        rest=[x for k,x in enumerate(X) if k not in (i,j)]
        for r,e in enumerate(M):
            v+=a*mark(e,X[i],X[j])*assign(M[:r]+M[r+1:],rest)
    return v


def split(M,X,A):
    # Direct odd-cut expression after division, without assignment sums.
    S=sum(M)
    v=0
    if len(M)<=3:
        selections=(I for I in power(S) if I.bit_count()%2 and sum(0<(e&I)<e for e in M)==1)
    else:
        selections=(sum(choice)+(1<<j) for e in M for j in bits(e)
                    for choice in product(*[(0,v) for v in M if v!=e]))
    for I in selections:
        w=factorial(I.bit_count()//2)*factorial((S-I).bit_count()//2)
        v+=w*sum(a*sign(X[i],I)*sign(X[j],S-I) for (i,j),a in A.items())
    return v*(-1)**(len(M)-1)


def divisor(M,X,R):
    t=0
    for a in range(1,(1<<len(M))-1):
        u=tuple(e for j,e in enumerate(M) if a>>j&1)
        v=tuple(e for j,e in enumerate(M) if not a>>j&1)
        t+=R[u]*assign(v,X)
    return t


def predicted(F,I,S,m):
    # One unused vertex of U inserted on a direct edge of F.
    t=0
    for e in F:
        i,j=bits(e)
        for a in bits((1<<m)-1-S):
            t+=clique(F,I)*clique((e,(1<<i)+(1<<a),(1<<j)+(1<<a)),I)
    return t


def settings(m,x,a):
    n=m+len(x)
    C={}
    even=[s for s in range(1,1<<m) if s.bit_count()%2==0]
    Ilist=[0]+[s for s in even if s.bit_count()<=m//2]
    for I in Ilist:
        w={(i,j) for i,j in combinations(bits(I),2)}
        vals=[direct(n,edges(m,x,a,z)^w) for z in range(1<<(m-1))]
        if I==0:
            Q,P=extract(m,n,vals)
            rows,_=invert(m,len(x),Q,P)
        for d in range(1,m//2+1):
            for ell in (3*d,3*d+1):
                sums=[perm(n,ell)//(2*ell)-2*v[ell-3] if ell<=n else 0 for v in vals]
                spec=walsh(sums+sums[::-1])
                for S in sub((1<<m)-1,2*d):
                    C[I,S,ell]=quotient(spec[S],1<<m)
    return C,rows,len(Ilist)*(1<<(m-1))


def recover(m,X,C):
    # The true A is not an input.
    R={}
    full=(1<<m)-1
    nobs=0
    for d in range(1,m//2+1):
        for S in sub(full,2*d):
            V=matches(S)
            H=[[conn(F,M) for M in V] for F in V]
            Q=[assign(M,X) for M in V]
            Z=[divisor(M,X,R) for M in V]
            J=[I for I in power(S) if I.bit_count()%2==0 and I.bit_count()<=d]
            basis=[[cut(M,I) for M in V] for I in J]
            eq=[]
            rhs=[]
            for I in J:
                g=[clique(F,I) for F in V]
                y=[sum(h*u for h,u in zip(col,g)) for col in zip(*H)]
                assert C[I,S,3*d]==sum(h*u for h,u in zip(Q,y))
                corr=sum(predicted(F,I,S,m)*sum(h*u for h,u in zip(row,Q))
                         for F,row in zip(V,H))
                rhs.append(C[I,S,3*d+1]-corr-sum(h*u for h,u in zip(y,Z)))
                eq.append([sum(h*u for h,u in zip(v,y)) for v in basis])
                nobs+=1
            co,rk=reduce_rows(eq,rhs,len(J))
            ref=sum(comb(2*d,2*p)-(comb(2*d,2*p-1) if p else 0)
                    for p in range(d//2+1))
            assert rk==ref
            for M,b in zip(V,zip(*basis)):
                t=sum(a*z for a,z in zip(co,b))
                assert t.denominator==1
                R[M]=int(t)
    return R,nobs


def checked(m,X,A):
    C,rows,nq=settings(m,X,A)
    assert rows==X and max(X)<1<<(m-1)
    R,obs=recover(m,rows,C)
    for M,v in R.items():
        assert v==split(M,X,A)
        assert v+divisor(M,X,R)==raw(M,X,A)
    print("direct",m,len(X),nq,"pairs of coefficients",obs,
          "matchings",len(R),"nonzero at top",
          sum(r!=0 and len(M)==m//2 for M,r in R.items()),flush=True)
    return R

def canon(edges):
    return tuple(sorted(edges,key=lambda x:x&-x))


def raw_alt(R,order):
    d=len(order)//2
    t=d-1
    assert t%2==0
    num=0
    for z in range(1<<t):
        F=[(1<<order[-2])+(1<<order[-1])]
        for i in range(0,t,2):
            for a in (0,1):
                F.append(sum(1<<order[2*u+((z>>u&1)^a)] for u in (i,i+1)))
        num+=sign(z,z)*R[canon(F)]
    return quotient(num,2**(d+t//2)*factorial(t//2)**2)


def det(x,y,order):
    n=len(order)
    r=x^y
    q=prod((sign(r,1<<j)-sign(r,1<<i))//2
           for i,j in zip(order[:-2:2],order[1:-2:2]))
    v=sum(sign(r,1<<j) for j in order[-2:])//2
    return q*v*sign(x,sum(1<<i for i in order))


def decode_mask(r,S):
    t=S.bit_count()//2-1
    r&=S
    if r.bit_count()==t:
        return r,1
    if r.bit_count()==t+2:
        return S-r,-1
    return None,0


def kernel_entry(t,B,D):
    j=(B&~D).bit_count()
    return Fr((-1)**j,comb(t+2,j))


def alt_check(X,A,S,R):
    n=S.bit_count()
    t=n//2-1
    targets={}
    c=0
    for (i,j),a in A.items():
        v,w=decode_mask(X[i]^X[j],S)
        if w:
            targets[v]=targets.get(v,0)+w*a*sign(X[i],S)
    rhs=[]
    G=[]
    for B in targets:
        s=0
        for a in permutations(bits(S-B)):
            order=tuple(u for p in zip(bits(B),a) for u in p)+a[-2:]
            val=raw_alt(R,order)
            assert val==sum(y*det(X[i],X[j],order) for (i,j),y in A.items())
            c+=1
            s+=val
        rhs.append(Fr(s,factorial(t+2)))
        G.append([kernel_entry(t,B,D) for D in targets])
    v,rank=reduce_rows(G,rhs,len(targets))
    if rank==len(targets):
        assert v==list(targets.values())
    print("alternating",n,"orders",c,"active masks",len(targets),"rank",rank,
          "averages",*[str(e) for e in rhs[:8]],"exact",targets,flush=True)


def orbit_check(quick):
    # Directly count the alternating projection and its second moment.
    for t in range(0,5 if quick else 7,2):
        B=(1<<t)-1
        n=2*t+2
        S=(1<<n)-1
        if t<=4:
            for j in range(t+1):
                D=(B>>j)|(((1<<j)-1)<<t)
                a=0
                for u in permutations(bits(S-B),t):
                    order=tuple(k for p in zip(bits(B),u) for k in p)+tuple(
                        sorted(set(bits(S-B))-set(u)))
                    a+=det(0,D,order)
                assert Fr(a,perm(t+2,t))==kernel_entry(t,B,D)
        # Fraction arithmetic; verify G^2=gamma*G without expanding all matrix rows.
        T=list(sub(S,t))
        gamma=Fr(t+3,3)
        v=[kernel_entry(t,B,D) for D in T]
        for j in range(t+1):
            E=(B>>j)|(((1<<j)-1)<<t)
            assert sum(y*kernel_entry(t,D,E) for D,y in zip(T,v))==gamma*kernel_entry(t,B,E)
        print("projection",n,len(T),"scale",gamma,flush=True)


def duplicate(quick):
    # Same data for many distinct choices, even including all b3 at step one.
    m=4
    X=[1,1,2,4,7,3,5,6,0,1]
    k=len(X)
    rng=Random(237282)
    A={e:rng.choice([-1,1]) for e in combinations(range(k),2)}
    for j in range(2,k):
        A[0,j],A[1,j]=1,-1
    U={(i,j) for i,j in combinations(range(m),2) if rng.randrange(2)}
    h={}
    for x in range(1<<(k-2)):
        for j in range(2,k):
            a=1-2*(x>>(j-2)&1)
            A[0,j],A[1,j]=a,-a
        E=edges(m,X,A,0)^U
        u=sum(sum(e in E for e in combinations(w,2))%2
              for w in combinations(range(m+k),3))
        h.setdefault(u,[]).append(x)
        r=[split(M,X,A) for s in range(1,1<<m) if s.bit_count()%2==0 for M in matches(s)]
        if not x:
            ref=r
        assert r==ref
    print("duplicate compressed data",2**(k-2),"b3 values",len(h),
          "largest bucket",max(map(len,h.values())),flush=True)



def separate(quick):
    m=6
    X=[1,4,14,19,28]
    E=list(combinations(range(len(X)),2))
    n=m+len(X)
    def b3(neg):
        v=[0]*n
        for u in combinations(range(n),3):
            if sum(e in neg for e in combinations(u,2))%2:
                for i in u:
                    v[i]+=1
        return quotient(sum(v),3),sorted(v)
    def show(value):
        A={e:1-2*(value>>j&1) for j,e in enumerate(E)}
        M=edges(m,X,A,0)
        first=[b3(M^set(e))[0] for h in range(3)
               for e in combinations([(0,j) for j in range(1,m)],h)]
        print("graph",value,b3(M),"original",direct(n,M),flush=True)
        from markers import polynomials
        return first,polynomials(m,X,A),b3(M)[1],A
    p,q=show(1),show(397)
    assert p[:2]==q[:2] and p[2]!=q[2]
    r=[polynomial_row(m,X,e) for e in E]
    def rank(v):
        return reduce_rows(v,[0]*len(v),len(v[0]))[1]
    before=rank(list(zip(*r)))
    B=[[split(M,X,{e:1}) for e in E] for M in matches(63)]
    after=rank(list(zip(*r))+B)
    assert (before,after)==(8,10)
    print("rank over Q",before,after,flush=True)
    for a,b in combinations(range(m),2):
        I=(1<<a)+(1<<b)
        def get_W(A):
            return sum(sign(z,63)*(perm(n,10)//20-2*direct(n,edges(m,X,A,z)^{(a,b)})[7])
                       for z in range(32))//32
        u,v=get_W(p[-1]),get_W(q[-1])
        if u!=v:
            print("separation I inclique",I,"Walsh at 63 length 10",u,v,flush=True)
            break
    else:
        raise AssertionError
    # At I=empty set these two records agree after projection, not necessarily before it.
    if not quick:
        for record in (p,q):
            a=record[-1]
            data,rows,nq=settings(m,X,a)
            assert rows==X
            R,obs=recover(m,X,data)
            assert all(v==split(M,X,a) for M,v in R.items())
            assert data[I,63,10]==(u if record is p else v)
            z={s:t for s,t in data.items() if s[0]==0}
            if record is p:
                ref=z
            else:
                assert ref==z
            print("11 vertices",nq,"settings, checked",obs,"pairs of coefficients",flush=True)


def polynomial_row(m,X,e):
    from markers import polynomials
    return polynomials(m,X,{e:1})[1]

def run(quick):
    separate(quick)
    transform_check(quick)
    orbit_check(quick)
    duplicate(quick)
    for m,X in ([(4,[0,2,3]),(5,[1,1,6])] if quick else
                [(4,[0,2,3]),(5,[1,1,6]),(6,[2,5,6,17]),(6,[0,3,5,6])]):
        A={e:(1 if u%3 else -1) for u,e in enumerate(combinations(range(len(X)),2))}
        R=checked(m,X,A)
        if m==6:
            alt_check(X,A,63,R)
    # Test the divided formula and alternating expression at higher degrees.
    rng=Random(13256)
    for d in ([3] if quick else [3,5,7]):
        m=2*d
        X=sorted(rng.sample(range(1<<(m-1)),4))
        A={e:rng.choice((-1,1)) for e in combinations(range(len(X)),2)}
        if d==3:
            R={M:split(M,X,A) for M in matches(63)}
            alt_check(X,A,63,R)
            continue
        class Split:
            def __getitem__(self,key):
                return split(key,X,A)
        nonzero=0
        for trial in range(7):
            order=rng.sample(range(m),m)
            if trial==6:
                X=[0,sum(1<<i for i in order[:-2:2])]
                A={(0,1):-1}
            a=raw_alt(Split(),order)
            nonzero+=a!=0
            assert a==sum(y*det(X[i],X[j],order) for (i,j),y in A.items())
        assert nonzero and a==-1
        print("higher order",d,"nonzero",nonzero,flush=True)
    print("PASS",flush=True)


if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("--quick",action="store_true")
    run(p.parse_args().quick)
