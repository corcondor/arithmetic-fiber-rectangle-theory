"""Finite certificates for longcycles.tex, correlation and trace identities.
Python 3.10+, standard library only. Run without -O.
"""
from fractions import Fraction as F
from collections import Counter
from itertools import combinations, permutations
from math import comb, factorial
from profiles import edge, edges, panels

if not __debug__:
    raise RuntimeError("Run with assertions")


def eye(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]


def mul(x,y):
    cols = list(zip(*y))
    return [[sum(a*b for a,b in zip(row,col)) for col in cols] for row in x]


def powers(A,limit):
    B = eye(len(A))
    for j in range(limit+1):
        yield j,B
        if j < limit:
            B = mul(B,A)


def tr(A):
    return sum(A[i][i] for i in range(len(A)))


def cycles(n,k):
    for verts in combinations(range(n),k):
        for tail in permutations(verts[1:]):
            if tail[0] < tail[-1]:
                v = (verts[0],)+tail+(verts[0],)
                yield frozenset(edge(i,j) for i,j in zip(v,v[1:]))


def moment_check(n):
    E = edges(n)
    def mask(seq):
        return sum(1<<E.index(e) for e in seq)
    tri = [(mask(t),set().union(*t)) for t in cycles(n,3)]
    rect = [mask(r) for r in panels(n)]
    assert set(rect) == {mask(r) for r in cycles(n,4)}
    v = list(range(n))
    local = comb(n-1,2)
    reps = 0
    for word in range(1<<comb(n-1,2)):
        neg = {e for i,e in enumerate(edges(n-1)) if (word>>i)&1}
        z = mask(neg)
        S = [[0 if i==j else 1-2*(edge(i,j) in neg) for i in v] for j in v]
        B = mul(S,S)
        t = [0]*n
        for a,who in tri:
            if (a&z).bit_count() & 1:
                for i in who:
                    t[i] += 1
        assert all(sum(B[i][j]*S[i][j] for j in v)==2*(local-2*t[i])
                   for i in v)
        b4 = sum((a&z).bit_count() & 1 for a in rect)
        tr4 = sum(x*x for row in B for x in row)
        assert tr4 == n*(n-1)*(2*n-3)+8*(len(rect)-2*b4)
        assert 3*b4*comb(n,3) <= 2*len(rect)*min(sum(t),3*comb(n,3)-sum(t))
        reps += 1
    print("moments",n,"normalized signings",reps)


def two_blocks(n):
    assert n%8==0
    m = n//8
    cards = []
    for distances in ({1,4},{1,3,4}):
        S = [[int(i!=j)*(1-2*(min((i//m-j//m)%8,(j//m-i//m)%8) in distances))
              for j in range(n)] for i in range(n)]
        B = mul(S,S)
        diag = [sum(B[i][j]*S[i][j] for j in range(n)) for i in range(n)]
        assert all(x==28*m*m-24*m+2 for x in diag)
        t,rem=divmod((n-1)*(n-2)-diag[0],4)
        assert rem==0
        q,rem=divmod(sum(x*x for row in B for x in row)-n*(n-1)*(2*n-3),8)
        assert rem==0
        b4,rem=divmod(3*comb(n,4)-q,2)
        assert rem==0
        cards.append((t,b4))
    assert cards[0][0]==cards[1][0]
    assert cards[0][1]-cards[1][1]==16*m**4
    print("same histogram",n,"incidence",cards[0][0],"negative fours",cards[0][1],cards[1][1])


def circulants():
    tables = []
    for distances in ({1,4},{1,3,4}):
        C = [[1-2*(min((i-j)%8,(j-i)%8) in distances)
              for j in range(8)] for i in range(8)]
        vals = [tr(x) for k,x in powers(C,32)]
        ab = [2,4]
        for i in range(2,33):
            ab.append(4*ab[-1]+4*ab[-2])
        if len(distances)==2:
            expected = [2*(2**k+(-2)**k+ab[k]) for k in range(33)]
        else:
            expected = [6**k+4*2**k+3*(-2)**k for k in range(33)]
        assert vals == expected
        tables.append(vals)
    assert tables[0][:4]==tables[1][:4]
    assert all(x<y for x,y in zip(tables[0][4:],tables[1][4:]))
    print("circulants degrees 0..32",tables[0][3:6],tables[1][3:6])


def half_star(n):
    assert n%2==1
    a=(n-1)//2
    neg={(0,j) for j in range(1,a+1)}
    S=[[0 if i==j else 1-2*(edge(i,j) in neg) for j in range(n)] for i in range(n)]
    root=[2,-1]
    checks=0
    for k,P in powers(S,n):
        if k>=2:
            root.append(-root[-1]+(n-1)*root[-2])
        assert tr(P)==(n-2)**k+root[k]+(n-3)*(-1)**k
        if 3<=k and n<=9:
            sign=cnt=0
            for T in cycles(n,k):
                sign+=(-1)**len(T&neg)
                cnt+=1
            assert cnt==comb(n,k)*factorial(k-1)//2
            assert F(sign,cnt)==1-F(k*(n-1),n*(n-2))
            checks+=1
    print("half star",n,"trace degrees",n+1,"cycle lengths",checks)


def fractions(n):
    import decimal
    decimal.getcontext().prec=40
    D=decimal.Decimal
    # odd n. Use the exact eigenvalue formula, without forming a large matrix.
    a=D(n-1)
    e=(D(4*n-3)).sqrt()
    top=(D(n-2)/a)**n
    plus=((e-1)/(2*a))**n
    minus=((-e-1)/(2*a))**n
    other=D(n-3)*(-1/a)**n
    moment=top+plus+minus+other
    signed=-1/D(n-2)
    print("limit",n,"mean",format(signed,".10f"),"trace",format(moment,".10f"),
          "absolute gap",format(abs(moment-signed),".10f"))


def profiles_test(n):
    # Coefficients of the binomial-moment expansion on a uniform labelled circle.
    # A path of two marked edges must be distinguished from two separated edges.
    E=edges(n)
    bysize={k:list(cycles(n,k)) for k in range(3,n+1)}
    tests=0
    for mask in range(1<<comb(n-1,2)):
        neg={e for i,e in enumerate(edges(n-1)) if mask>>i&1}
        m=len(neg)
        degrees=[sum(i in e for e in neg) for i in range(n)]
        A=sum(comb(d,2) for d in degrees)
        for k,C in bysize.items():
            hist=Counter(len(neg&T) for T in C)
            first=sum(j*w for j,w in hist.items())
            second=sum(comb(j,2)*w for j,w in hist.items())
            assert F(first,len(C))==F(k*m,comb(n,2))
            want=F(k*A,n*comb(n-1,2))
            if k>=4:
                want+=F((comb(k,2)-k)*(comb(m,2)-A),3*comb(n,4))
            assert F(second,len(C))==want
            tests+=1
    print("factorial moments",n,"length cases",tests)


if __name__=="__main__":
    for n in range(4,8):
        moment_check(n)
    for n in range(3,7):
        profiles_test(n)
    circulants()
    for n in (8,16,24,40,80):
        two_blocks(n)
    for n in (3,5,7,9,15,33):
        half_star(n)
    for n in (9,101,1001,10001,100001):
        fractions(n)
