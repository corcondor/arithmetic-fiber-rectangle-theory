"""Check the spectrum comparison in Sections 37.142 onward. Python 3.10+, no dependencies."""
from pathlib import Path
from itertools import combinations, permutations, product
from math import comb
import sys

DATA=Path(__file__).resolve().parent.parent/'results'
def template(m,s):
    N=m+12+s
    g=[[0]*N for _ in range(N)]
    def link(i,j):
        assert i!=j and not g[i][j]
        g[i][j]=g[j][i]=1
    for i in range(m-1):link(i,i+1)
    v=m
    for end,p,q in ((0,3,3),(m-1,4,4+s)):
        link(end,v)
        root=v;v+=1
        for t in p,q:
            last=root
            for _ in range(t-1):
                link(last,v);last=v;v+=1
            link(last,root)
    assert v==N and all(sum(row)%3==2 for row in g)
    return g


def signing(m,s,word):
    orig=template(m,s)
    index=[(i,j) for i in range(len(orig)) for j in range(4 if i<m else 1)]
    def val(a,b):
        i,j=a
        k,l=b
        if i!=k:
            return 1-2*orig[i][k]
        if j==l:
            return 0
        return (1-2*int(not j or not l))*(1-2*word[i])
    return [[val(a,b) for b in index] for a in index]


def determinant(mat):
    # Fraction-free Bareiss determinant with pivoting.
    a=[r[:] for r in mat]
    p=d=1
    for k in range(len(a)-1):
        m=next((i for i in range(k,len(a)) if a[i][k]),None)
        if m is None:
            return 0
        if k!=m:
            a[k],a[m]=a[m],a[k]
            d=-d
        for i in range(k+1,len(a)):
            for j in range(k+1,len(a)):
                a[i][j],rest=divmod(a[k][k]*a[i][j]-a[i][k]*a[k][j],p)
                assert not rest
        p=a[k][k]
    return d*a[-1][-1] if a else 1


def evaluate(S,x,drop=-1):
    return determinant([[x-r[j] if i==j else -r[j] for j in range(len(S)) if j!=drop]
                        for i,r in enumerate(S) if i!=drop])


def ranktest(m,s):
    # C=J-I+G over F_3. Save just the m rows of its powers needed for the path.
    g=template(m,s)
    N=len(g)
    nbr=[[j for j in range(N) if g[i][j]] for i in range(N)]
    R=[[int(i==j) for j in range(N)] for i in range(m)]
    cols={}
    for k in range(N):
        v=[R[i][i] for i in range(m)]
        for i in range(m):
            if not v[i]:
                continue
            if i not in cols:
                cols[i]=[(v[i]*x)%3 for x in v];break
            a=v[i]
            v=[(x-a*y)%3 for x,y in zip(v,cols[i])]
        if len(cols)==m:
            return k
        R=[[(b-row[j]+sum(row[t] for t in nbr[j]))%3 for j in range(N)]
           for row in R for b in (sum(row),)]
    raise AssertionError((m,s,len(cols)))



def coeffs9(S,prime=9):
    """Schur complement series over the integers or modulo a supplied modulus."""
    a=[1]
    red=lambda x: x%prime if prime else x
    N=len(S)
    for k in range(N-1,-1,-1):
        # Border via the Schur complement of the current trailing submatrix.
        d=N-k
        v=S[k][k+1:]
        b=[1,-S[k][k]]
        t=v
        for j in range(d-1):
            b.append(red(-sum(x*y for x,y in zip(v,t))))
            if j+2<d:
                t=[red(sum(x*y for x,y in zip(r[k+1:],t))) for r in S[k+1:]]
        a=[red(sum(a[j]*b[i-j] for j in range(min(i+1,d)))) for i in range(d+1)]
    return a


def read_path(m,s,words):
    # Compare all pairs of words of common weight against the predicted pivot.
    cnt=0
    for w,v in combinations(words,2):
        if sum(w)!=sum(v):
            continue
        first,i,ways=min((min(2*j+3,2*(m+1-j)+4),j,
                          4 if 2*j+3<2*(m+1-j)+4 or s==0 else 2)
                         for j in range(1,m+1) if w[j-1]!=v[j-1])
        a,b=words[w],words[v]
        assert first+3<=m+6 and a[:first+3]==b[:first+3]
        assert (a[first+3]-b[first+3])%9==3*ways*(w[i-1]-v[i-1])%9
        cnt+=1
    assert len({tuple(z) for z in words.values()})==len(words)
    return cnt


def long_pairs(quick):
    results=[]
    for m in range(2,9 if quick else 41):
        # Exactly two 4-vertex blocks. Other positions are singletons.
        s=0
        i=(m+1)//2
        val=[]
        for t in range(2):
            g=template(m,s)
            sizes=[4 if j in (i-1,i) else 1 for j in range(len(g))]
            v=[(j,l) for j in range(len(g)) for l in range(sizes[j])]
            A=[[0 if (j,h)==(k,l) else (1-2*g[j][k] if j!=k else
                 (1-2*int(j==i-t))*(1-2*int(not h or not l))) for k,l in v] for j,h in v]
            val.append(coeffs9(A,None))
        p=next(z for z,e in enumerate(zip(*val)) if (e[0]-e[1])%9)
        # m=2d: centers d,d+1, earliest left NB walk has length 2d+3.
        # m=2d+1: centers d+1,d+2, earliest right NB walk has length 2d+4.
        assert p==m+6
        d=m//2
        if m>=6 or m%2:
            f=next(z for z,e in enumerate(zip(*val)) if e[0]!=e[1])
            expected=d+5 if m%2 else d+8
            magnitude=288*2**(d+1) if m%2 else 1152*2**(d+4)
            assert f==expected and abs(val[0][f]-val[1][f])==magnitude,(
                m,f,expected,val[0][f]-val[1][f],magnitude)
        results.append(p)
    print("two middle blocks: first mod-9 split",*results)


def test_caps(quick):
    last=8 if quick else 32
    for s in range(4):
        degrees=[ranktest(m,s) for m in range(1,last+1)]
        print('path rank',s,'lengths',1,last,'last powers',*degrees,flush=True)
    # One nonzero difference at even just one evaluation point suffices.
    n_words=n_pairs=0
    for s in range(4):
        for m in range(1,4 if quick else 7):
            signs=set(); words={}
            for w in product(range(2),repeat=m):
                A=signing(m,s,w)
                n_words+=1
                words[w]=coeffs9(A)
                z=len(A)+1
                d=evaluate(A,z)
                assert d%9==sum(v*z**i for i,v in enumerate(words[w][::-1]))%9
                assert (sum(w),d) not in signs
                signs.add((sum(w),d))
                G=template(m,s)
                a=[[(z if i==j else 2*row[j]-1) for j in range(len(G))] for i,row in enumerate(G)]
                b=1
                for i,t in enumerate(w):
                    u=1-2*t
                    # Multiply the entire block row by 4(z-2u).
                    a[i]=[v*4*(z-2*u) for v in a[i]]
                    a[i][i]=(z+u)*(z-3*u)
                    b*=(z+u)**2
                assert determinant(a)*b==d
            n_pairs+=read_path(m,s,words)
    print('module word tests',n_words,'equal weight pairs',n_pairs)


def simple_cycles(S):
    n=len(S)
    out=[]
    for j in range(3,n+1):
        count=0
        for V in combinations(range(n),j):
            for t in permutations(V[1:]):
                if t[0]>t[-1]:
                    continue
                a=V[0];v=1
                for b in t:
                    v*=S[a][b];a=b
                count+=v*S[a][V[0]]<0
        out.append(count)
    return out


def test_sachs():
    case=(DATA/'collisions_8.txt').read_text().splitlines()[0].split()
    found=[]
    for code in map(int,case[-2:]):
        S=[[0]*8 for _ in range(8)]
        for i in range(1,8):
            for j in range(i):
                S[i][j]=S[j][i]=1-2*(code&1) if j else 1
                if j:
                    code//=2
        v=simple_cycles(S)
        assert v==list(map(int,case[2:8]))
        h=[0]*8
        for i,j,k in combinations(range(8),3):
            if S[i][j]*S[j][k]*S[k][i]<0:
                for x in (i,j,k):h[x]+=1
        c6=sum(determinant([[S[i][j] for j in J] for i in J]) for J in combinations(range(8),6))
        print('small example',v,'incidence',sorted(h),'sum of squares',sum(x*x for x in h),'c6',c6)
        found.append((c6,sum(x*x for x in h)))
        # Verify the reduction to both ordinary polynomials at more than the degree.
        for k in range(8):
            Y=[j for j in range(8) if j!=k]
            A=[[int(i!=j and S[i][k]*S[j][k]*S[i][j]<0) for j in Y] for i in Y]
            B=[[int(i!=j)-A[i][j] for j in range(7)] for i in range(7)]
            for y in range(-4,5):
                z=-2*y-1
                assert (-2)**7*evaluate(A,y)==(1+z)*evaluate(S,z,k)-evaluate(S,z)
                z=2*y+1
                assert 2**7*evaluate(B,y)==(1-z)*evaluate(S,z,k)+evaluate(S,z)
    assert found[0][0]-found[1][0]==-8*(found[0][1]-found[1][1])!=0


def census():
    assert all(((1<<31)-1)%i for i in range(2,46341))
    assert max(comb(13,i)**2*max(0,i-1)**i for i in range(14))<(2**30-1)**2
    original=(DATA/'ncv_spectrum.txt').read_text().splitlines()
    other=(DATA/'spec_mod.txt').read_text().splitlines()
    assert [x for x in original if not x.startswith("first split")] == [
        x for x in other if not x.startswith("roots-any-partner")]
    assert len(other)==42
    for n in range(8,14):
        row=other[7*(n-8):7*(n-7)]
        names=['n','classes-full-card-both-deck-six','pairs-full-card-both-deck-six',
               'first-difference','deck-overlap','full-and-overlap','roots-any-partner']
        assert [s.split()[0] for s in row]==names
        k,groups,classes,pairs=map(int,row[0].split()[1::2])
        assert k==n
        cls,cnt,F,O,H,R=[list(map(int,s.split()[1:])) for s in row[1:]]
        assert len(F)==len(H)==len(R)==len(O)==n+1
        assert sum(F)==sum(O)==pairs and F[0]==sum(H)==cnt[0]
        assert pairs-O[0]==cnt[1] and cnt[2]==sum(H[1:]) and cnt[3]==H[n]==O[n]
        assert cnt[4]==pairs-F[6] and sum(R)==classes and classes-R[0]==cls[2]
        print('n',n,'collision pairs',pairs,'mismatch c6',F[6],
              'same spectrum and matched roots',sum(j*v for j,v in enumerate(R)))



def nine_compare(quick):
    from random import Random
    from nine import gadget,outside
    rng=Random(37261228)
    cut=20 if quick else 80
    counts={}
    for n in range(9,14 if quick else 19):
        hist={}
        for _ in range(cut):
            t=n-9
            sig=[rng.choice((-1,1)) for _ in range(6)]
            mask=rng.randrange(1<<(4*t+t*(t-1)//2))
            cards=[]
            for osign in (0,1):
                edges=outside(t,gadget(sig,osign),mask)
                S=[[0 if i==j else 1-2*int((min(i,j),max(i,j)) in edges)
                    for j in range(n)] for i in range(n)]
                p=coeffs9(S,None)
                ls=[]
                for i in range(n):
                    # All powers of one column in the original coordinates.
                    a=[int(j==i) for j in range(n)]
                    v=[]
                    for _ in range(n):
                        v.append(a[i])
                        a=[sum(x*y for x,y in zip(row,a)) for row in S]
                    ls.append(tuple(v))
                if osign==0:
                    p0=p
                    g=ls[4:]
                    h=[j for j in range(n) if j!=8]
                    b=[S[j][8] for j in h]
                    transfer=[]
                    for _ in range(n-1):
                        transfer.append(sum(b[:4]))
                        b=[sum(S[j][k]*v for k,v in zip(h,b)) for j in h]
                else:
                    assert p==p0 and ls[4:]==g
                cards.append(ls[:4])
            match=0
            for h in cards[0]:
                if h in cards[1]:
                    cards[1].remove(h);match+=1
            assert (match==4)==(not any(transfer))
            hist[match]=hist.get(match,0)+1
        counts[n]=sorted(hist.items())
    print("nine-point reflection: sample size",cut,"per n, extra matches",counts)


if __name__=='__main__':
    test_sachs()
    nine_compare('--quick' in sys.argv)
    test_caps('--quick' in sys.argv)
    long_pairs('--quick' in sys.argv)
    if '--local' not in sys.argv:
        census()
    print('PASS')
