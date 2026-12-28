"""Third-order data, arithmetic rectangles and Hamilton cycles (Python 3.10+).
All outputs use exact integers or rationals. The sign of a cycle is its edge product.
"""
from itertools import combinations, product
from collections import Counter
from math import comb, factorial
from spin import energy, ij, coeff, bouquet, ring
from fractions import Fraction as Q


def walsh(q, f):
    assert q >= 4 and q & (q-1) == 0 and f % 2 == 0 and f < (1 << q)
    return [sum((-1)**((f >> a & 1) + (a & x).bit_count()) for a in range(q))
            for x in range(q)]


def make(q, f, s=0, missing=()):
    """The extra s positive vertices may have holes between them."""
    r = 2*q+1
    n = r+s
    M = [[int(i != j) for j in range(n)] for i in range(n)]
    for i, j in missing:
        assert 0 <= i < j < s
        M[r+i][r+j] = M[r+j][r+i] = 0
    for x in range(q):
        for a in range(q):
            M[x][q+a] = M[q+a][x] = (-1)**((f >> a & 1) + (a & x).bit_count())
    return M


def triangles(M):
    """No use of row/column labels. Also accepts missing edges."""
    n = len(M)
    t = [0]*n
    C = [[0]*n for _ in range(n)]
    for i,j,k in combinations(range(n), 3):
        if M[i][j]*M[j][k]*M[k][i] < 0:
            for v in (i,j,k):
                t[v] += 1
            for a,b in ((i,j),(j,k),(k,i)):
                C[a][b] += 1
                C[b][a] += 1
    profiles = []
    for v in range(n):
        H = tuple(sorted(c for w,c in enumerate(C[v]) if M[v][w]))
        assert sum(H) == 2*t[v]
        profiles.append(H)
    return tuple(sorted(t)), tuple(sorted(profiles))


def decode(q, t, s=0):
    """Recover the signed multiset from h alone when c odd or c>=q."""
    c = s+1
    assert c % 2 or c >= q
    cnt = Counter(t)
    cnt[q*(q-1)//2] -= c+1
    cnt[q*q//4+(q+c-1)*q//2] -= q-1
    assert min(cnt.values()) >= 0 and sum(cnt.values()) == q
    from math import isqrt
    rad = [(q+c)**2 + 2*q*(q-1) - 4*v for v in cnt.elements()]
    u = [isqrt(m) for m in rad]
    assert all(y*y == x for x,y in zip(rad,u))
    if c < q:
        u = [y if y%4 == 1 else -y for y in u]
        if sum(u) < 0:
            u = [-y for y in u]
    assert sum(u) == q*(c+1)
    return tuple(sorted(y-c for y in u))


def triple(w):
    q = len(w)
    return sum(w[x]**2*w[y]**2*w[z]**2*(w[z]+3)*w[x^y^z]
               for x,y,z in product(range(q),repeat=3))


def augmented(q, profiles):
    """Decode I with no vertex labels and no edge pairing information."""
    t = [sum(row)//2 for row in profiles]
    W = decode(q, t)
    a = sum(w*w for w in W)
    b = sum(w**3 for w in W)
    if max(W) == q:
        assert W == (0,)*(q-1)+(q,)
        return q*a*a*(b+3*a)
    mod = (W[0]+1) % 4
    assert all((w+1)%4 == mod for w in W)
    columns = [H for H in profiles if 0 not in H and sum(2*x>q for x in H) == q]
    assert len(columns) == q-1
    I = a*a*(b+3*a)
    for H in columns:
        a = b = 0
        check = []
        for k in H:
            if 2*k <= q:
                continue
            u = 2*q+1-2*k
            sign = 1 if u%4 == mod else -1
            w = sign*u-1
            check.append(w)
            a += sign*w*w
            b += sign*w**3
        assert tuple(sorted(check)) == W
        I += a*a*(b+3*a)
    return I


def planes(q, f):
    A = B = 0
    for i,j,k in combinations(range(q),3):
        a = i^j^k
        if k < a and ((f>>i)^(f>>j)^(f>>k)^(f>>a)) & 1:
            A += 1
            B += int(i == 0)
    return A,B


def basis(q, f):
    w = walsh(q,f)
    A,B = planes(q,f)
    assert 48*q*A == q**4-sum(x**4 for x in w)
    assert 12*q*B == q**3-sum(x**3 for x in w)
    return A,B


def recover(q, f):
    M = make(q,f)
    t,H = triangles(M)
    W = decode(q,t)
    w = walsh(q,f)
    assert W == tuple(sorted(w))
    I = augmented(q,H)
    assert I == triple(w)
    return t,H,I


def histogram():
    for q in (4,8):
        for f in range(0,1<<q,2):
            recover(q,f)
        print('complete K, q', q, 'all normalized sign patterns', 1<<(q-1))
    for q,mask in ((16,0x1234),(32,0x6da74a48),(64,0x17848271639f1a12)):
        recover(q,mask)
    # All normalized functions in dimension 4. No full graph enumeration here.
    families = {}
    q = 16
    for f in range(0,1<<q,2):
        W = tuple(sorted(walsh(q,f)))
        families.setdefault(W,f)
    assert len(families)==14
    for f in families.values():
        recover(16,f)
    print('q 16, Walsh distributions', len(families))
    f,g = 0x1e,0x7e
    ts = [triangles(make(16,u,1))[0] for u in (f,g)]
    assert ts[0] == ts[1] and sorted(walsh(16,f)) != sorted(walsh(16,g))
    print('q 16, c 2, equal h, A B', basis(16,f),basis(16,g))
    f,g = 0x33acff94,0x655bcbba
    a,b,I = recover(32,f)
    x,y,J = recover(32,g)
    assert a == x and b != y
    assert (I,J) == (14097055744,13090422784)
    print('K65, equal h, unequal edge profiles, I',I,J,'atlas delta b15',-39*(I-J))
    f = sum((((a>>3)&a).bit_count()%2)<<a for a in range(64))
    g = f ^ sum(1<<a for a in range(64) if a%8==7)
    assert set(walsh(64,f)) == set(walsh(64,g)) == {-8,8}
    assert recover(64,f) == recover(64,g)
    print('K129, equal profiles, quadratic and cubic',hex(f),hex(g))


def tours(r,ell):
    """Enumerate directed tours using only the host, with fixed start."""
    s = r-1+ell
    n = r+s
    full = (1<<n)-1
    outside = (1<<r)-1
    M = [full ^ (1<<v) if v < r else outside if v < r+r-1
         else (outside | (full ^ ((1 << (2*r-1))-1))) ^ (1<<v) for v in range(n)]
    def go(v,left,used):
        if not left:
            if M[v]&1:
                assert not used and v >= r
                return 1
            return 0
        total = 0
        nxt = M[v]&left
        while nxt:
            bit = nxt & -nxt
            w = bit.bit_length()-1
            total += go(w,left ^ bit,used or (v<r and w<r))
            nxt ^= bit
        return total
    count = go(0,full^1,False)
    assert count == factorial(r)*factorial(r-1)*factorial(ell)
    return count//2


def trapped():
    for r in range(2,6):
        print('hidden clique',r,'tours at ell 1..3',[tours(r,ell) for ell in (1,2,3)])
    J = [(0,1)]+[(a,b) for a in (0,1) for b in (2,3,4)]
    weights = [coeff(es) for es in (ring(7),bouquet(3,4),J)]
    assert weights == [Q(-231,16), Q(-43,4), Q(21,32)]
    print('order 7, signed weights', *weights)
    q = 4
    r = 2*q+1
    for ell in (1,2):
        s = r-1+ell
        holes = [(i,j) for i,j in combinations(range(s),2) if i < r-1]
        for f in range(0,1<<q,2):
            M = make(q,f,s,holes)
            n = len(M)
            signs = {ij(i,j):M[i][j] for i,j in combinations(range(n),2) if M[i][j]}
            t,H = triangles(M)
            assert decode(q,t,s)==tuple(sorted(walsh(q,f)))
            E,P = energy(n,signs,7,local=True)
            deg = [sum(1 for i,j in combinations(range(n),2) if M[v][i]*M[i][j]*M[j][v])
                   for v in range(n)]
            assert tuple(sorted((d-p)/2 for d,p in zip(deg,P)))==t
            T = sum(x*x for x in t)
            if not f:
                T0,E0 = T,E
            A,B = basis(q,f)
            D = A+(s+1)*B
            assert E[:6]==E0[:6] and E[6]-E0[6]==-63*q*D
            assert T-T0==-3*q*D
            db6 = -6*q*D
            db7 = 2*(q+s-5)*db6-6*q*(q*(s+2)-2*len(holes))*B
            assert 8*(E[7]-E0[7]) == 145*db7+351*db6
            if f==2:
                print('q 4, ell',ell,'swap at 1, D',D,'delta T',T-T0,'delta e6',E[6]-E0[6],'delta e7',E[7]-E0[7])
        print('host',n,'vertices, tours',factorial(r)*factorial(r-1)*factorial(ell)//2)


if __name__=="__main__":
    assert __debug__
    histogram()
    trapped()
    print('PASS')
