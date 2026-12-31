"""Small exact checks for the crossing ratio using Python 3.10+.

Rebuild the complete-graph pair. Count simple cycles by direct traversal and
compute the shortest flip paths in the full block, without merging charge types.
This evaluates the leading small-field coefficient, not a finite-field spectrum.
"""
from fractions import Fraction as F
from itertools import product, combinations
from math import prod, factorial

def parity(sign):
    return [v for v in product((-1,1),repeat=4) if prod(v)==sign] + [(-1,)*4]

def graph(columns):
    h,N=4,len(columns)
    def entry(i,j):
        if i==j:return 0
        if i>j:return entry(j,i)
        if i>=h:return 1
        if j<h:return -1
        return columns[j-h][i]
    return [[entry(i,j) for j in range(h+N)] for i in range(h+N)]

def cycles(S):
    # Fix the smallest vertex and divide out reversal.
    n=len(S)
    c=[0]*7
    def visit(i,j,mask,d,w):
        if d>=3 and w*S[j][i]<0:c[d]+=1
        if d<6:
            for k in range(i+1,n):
                if not (mask>>k)&1:
                    visit(i,k,mask|(1<<k),d+1,w*S[j][k])
    for i in range(n):
        visit(i,i,0,1,1)
    assert all(v%2==0 for v in c)
    return tuple(v//2 for v in c[3:])

def charge(s,T):
    return sorted(sum(u*v for u,v in zip(s,col)) for col in T)

def layer(T,r):
    return sum(F(1,2*(len(T)-1+x)) for s in product((-1,1),repeat=4) if s.count(1)==r
               for x in charge(s,T)) / (4 if r==1 else 6)

def paths(q):
    N=len(q)
    vals=[F(1)]
    for mask in range(1,1<<N):
        bits=[i for i in range(N) if (mask>>i)&1]
        t=len(bits)
        v=sum(vals[mask^(1<<i)] for i in bits)
        cost=2*(t*(N-t)+sum(q[i] for i in bits))
        if t<N:
            assert cost>0
            v/=cost
        vals.append(v)
    return vals[-1]

def analyze(T):
    S=graph(T)
    c=cycles(S)
    d=[sum(col[i]!=col[j] for col in T) for i,j in combinations(range(4),2)]
    rectangles=sum(k*(len(T)-k) for k in d)
    qs={tuple(charge(s,T)) for s in product((-1,1), repeat=4) if sum(s)==0}
    assert len(qs)==1
    q=next(iter(qs))
    g=paths(q)
    print('cycles', *c,'rectangles',rectangles,'charges',*q,'gamma',g)
    assert rectangles==120
    return c,sum(z**4 for z in q),g

def check():
    T1,T2=parity(1),parity(-1)
    c,p,g=analyze(T1)
    d,q,f=analyze(T2)
    assert c==(114,944,7260,50320) and d==(114,944,7260,50272)
    db=c[-1]-d[-1]
    assert p-q==8*db==384
    assert g/f==F(48547267998125,46324644585351)
    u,v=layer(T1,2),layer(T2,2)
    z,w=layer(T1,1),layer(T2,1)
    slope=u-v
    alpha=F(1,4)+(u+v-z-w)/4
    assert slope==F(1,120) and z-w==-slope and alpha==F(41,160)
    X=(g-f)/(slope*9*(g+f)/2)
    Y=prod(F(8+2*j-4,9) for j in range(5))*(9**4)*(g-f)/(4*db*(g+f)/2)
    assert X==Y==F(44452468255480,71153934437607)
    print('gamma ratio',g/f,'crossing shift',alpha,'slope times sqrt(6)',slope)
    print('coefficient of crossing difference divided by sqrt(6)',(g-f)/slope)
    print('normalized crossing ratio X(4,9)', X)
    for m,L,zeta in [(2,-36,-64),(3,1728,-F(12096,25))]:
        h=4*m+2
        a=h//2
        pref=F((-1)**a*factorial(a-1),h)
        coeff=-F(16*m*factorial(m),m+1)*L
        assert coeff==((-1)**m)*5*pref*zeta
        print('h',h,'m',m,'pairing',coeff,'motivic coordinate',pref*zeta)

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Assertions required")
    check()
