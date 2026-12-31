"""Reproduce graph, Monster, modular and exchange-energy checks with stdlib Python."""
from fractions import Fraction as F
from itertools import permutations, combinations
from math import comb, gcd, prod
if not __debug__: raise ValueError("Use Python without -O.")

R=8
N=R*R
B=2*N+4
def plus(*polys):
    t={}
    for a in polys:
        for i,x in a.items(): t[i]=t.get(i,0)+x
    return {i:x for i,x in t.items() if x}
def times(c,a):
    return {i:x*c for i,x in a.items() if c*x}
def mul(a,b):
    t={}
    for i,x in a.items():
        for j,y in b.items():
            if i+j<=B:t[i+j]=t.get(i+j,0)+x*y
    return {i:x for i,x in t.items() if x}
def power(a,e):
    b={0:1}
    for _ in range(e):b=mul(b,a)
    return b

# Work in w=q^(1/2) to evaluate the theta constants to degree 132.
t2=mul({2:256},power({i*(i+1):1 for i in range(B) if i*(i+1)<=B},8))
t3=power({i*i:(2 if i else 1) for i in range(B) if i*i<=B},8)
t4=power({i*i:2*(-1)**i if i else 1 for i in range(B) if i*i<=B},8)
num=times(32,power(plus(t2,t3,t4),3))
den=mul(t2,mul(t3,t4))
assert min(den)==2 and den[2]==256
assert all(not i%2 for i in (*num,*den))
j={}
for k in range(-1,N+1):
    c=num.get(2*k+2,0)-sum(j[u]*den.get(2*k+2-2*u,0) for u in j)
    assert c%256==0
    j[k]=c//256
assert j[0]==744
j[0]=0
# McKay-Thompson series 2B = q^{-1} prod_{m odd}(1-q^m)^24 + 24.
eta={0:1}
for m in range(1,N+2,2):
    eta=mul(eta,{m*k:(-1)**k*comb(24,k) for k in range(25) if m*k<=N+1})
tw={k:eta.get(k+1,0) for k in range(-1,N+1)}
assert tw[0]==-24
tw[0]=0
assert [j[i] for i in range(1,5)]==[196884,21493760,864299970,20245856256]
assert [tw[i] for i in range(1,5)]==[276,-2048,11202,-49152]

# H(u)=1-T(q)u+sum_{k>=1} c(k)u^{k+1}. F_r=[u^r](-uH'/H).
def faber(c):
    h=[{0:1},times(-1,c)]+[{0:c[k]} for k in range(1,R)]
    P=[{}]
    for r in range(1,R+1):
        P.append(plus(times(-r,h[r]),*(times(-1,mul(h[a],P[r-a])) for a in range(1,r))))
        assert {k:v for k,v in P[r].items() if k<=0}=={-r:1}
        for s in range(1,R+1):
            rhs=sum((r//d)*(j if d%2==0 else c)[r*s//(d*d)]
                    for d in range(1,gcd(r,s)+1) if r%d==0 and s%d==0)
            assert P[r].get(s,0)==rhs,(r,s,P[r].get(s,0),rhs)
    return P
p1,p2=faber(j),faber(tw)
print('Borcherds (8.3) and Faber: 128 coefficient checks.')
def evaluate4(x,c):
    return x**4-4*c[1]*x*x-4*c[2]*x+2*c[1]**2-4*c[3]
def cm():
    # Arithmetic in Q(sqrt(2)).
    def mult(u,v):return (u[0]*v[0]+2*u[1]*v[1],u[0]*v[1]+v[0]*u[1])
    def power2(u,a):
        t=(1,0)
        for _ in range(a):t=mult(t,u)
        return t
    def jdouble(lam):
        a,b=lam
        u,v=mult(lam,lam)
        num=mult((16,0),power2((u-16*a+16,v-16*b),3))
        x,y=mult(power2(lam,4),(1-a,-b))
        return mult(num,(F(x,x*x-2*y*y),F(-y,x*x-2*y*y)))
    l=(17,-12)
    assert mult(l,(3,2))==(3,-2)
    j2=jdouble((F(1,2),0))
    j4=jdouble(l)
    assert j2==(287496,0) and j4==(41113158120,29071392966)
    f=evaluate4(984,j)
    assert f==4*(j4[0]-744)+2*(j2[0]-744)+984==164453203992
    print('j(2i), j(4i) in basis (1,sqrt(2)):',tuple(map(int,j2)),tuple(map(int,j4)))
    print('F_4(984), 256 F_4(984)^2:',f,256*f*f)
cm()
s0=['++++++++','+++----+','++-+--+-','++----++']
s1=['++++++++','++++--++','++---+-+','++---++-']
pairs=list(combinations(range(4),2))
def data(rows):
    S=[[1 if x=='+' else -1 for x in row] for row in rows]
    cycles={}
    # Fix the minimum row at the start and quotient reversal of the cycle.
    for k in (2,3,4):
        neg=cycles[2*k]=[]
        for rr in permutations(range(4),k):
            if rr[0]!=min(rr):continue
            for cc in permutations(range(8),k):
                if cc[1]<cc[0]:continue
                if prod(S[rr[i]][cc[i]]*S[rr[i-1]][cc[i]] for i in range(k))<0:
                    neg.append(sum(1<<r for r in rr)+sum(1<<(4+c) for c in cc))
    b4,b6,b8=map(len,cycles.values())
    D=sum(not(a&b) for a,b in combinations(cycles[4],2))
    assert [b4,b6,b8]==[88,672,2512]
    # Direct psi, Q psi on all injections; first and second energy coefficients.
    v={z:prod(S[i][a] for i,a in enumerate(z)) for z in permutations(range(8),4)}
    dot=norm=0
    for z,x in v.items():
        y=0
        for i,k in pairs:
            w=list(z);w[i],w[k]=w[k],w[i]
            y+=(x-v[tuple(w)])//2
        dot+=x*y
        norm+=y*y
    L=F(dot,len(v))
    T=L**2-F(norm,len(v))
    assert L==F(2*b4,56)
    assert T==L**2-5*L+F(3*b6,8*7*6)-F(8*D,8*7*6*5)
    # Squarefree part of [t^8]R by inclusion-exclusion on induced graphs.
    # Log det has traces of order 4 and 8; the order 2 term vanishes.
    d8=d44=0
    for m in range(1,9):
        weight=(-1)**(8-m)*comb(12-m,8-m)
        for A in combinations(range(12),m):
            I=[i for i in A if i<4]
            J=[i-4 for i in A if i>=4]
            if not I or not J:continue
            G=[[sum(S[i][a]*S[k][a] for a in J) for k in I] for i in I]
            G2=[[sum(x*y for x,y in zip(u,vv)) for vv in G] for u in G]
            n=len(I)*len(J)
            d4=2*(n**2-sum(x*x for u in G for x in u))
            d8+=weight*2*(n**4-sum(x*x for u in G2 for x in u))
            d44+=weight*d4*d4
    coeff8,coeff44=F(d8,8),F(d44,32)
    assert coeff8==4*b8 and coeff44==16*D
    print('b4,b6,b8,D,L,T,coeff8,coeff44:',b4,b6,b8,D,L,T,coeff8,coeff44)
    ans=[]
    for P,c in ((p1,j),(p2,tw)):
        total=plus(times(coeff8,P[8]),times(coeff44,mul(P[4],P[4])))
        assert total[-8]==4*b8+16*D
        assert total[-3]==128*c[4]*D
        ans.append(total[-3])
    return D,T,ans
d0,t0,m0=data(s0)
d1,t1,m1=data(s1)
assert d0==340 and d1==356 and t1-t0==F(-8,105)
print('Delta T:',t1-t0)
for i,c in enumerate((j,tw)):
    diff=m1[i]-m0[i]
    print('Delta [t^8 q^-3] for',('1A','2B')[i],diff)
    assert diff==2048*c[4]==-16*8*7*6*5*c[4]*(t1-t0)
print('PASS')
