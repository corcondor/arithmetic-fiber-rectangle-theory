"""Check the two boundary maps and the adjacent-pair correction.
This program tests each power of the augmentation ideal, not just invertibility.
"""
from chord import Chord, clear, residue, rank_mod
from math import comb


def check(p,m,top):
    c = Chord(p,m)
    q, h, N = c.q, c.h, c.N
    def pol(n,t):
        return [residue(x,p) for x in c.B(n,t)]
    errs = {}
    def raises(matrix, correction, tag):
        # Successive forward differences at 0 are images of (X-1)^j.
        z = [u.copy() for u in matrix]
        if correction:
            z[0] = [(v-sum(row))%p for v,row in zip(z[0],zip(*matrix))]
        for j in range(q):
            u = z[0]
            for l in range(j+1):
                assert sum(u[a]*comb(a,l) for a in range(l,q))%p == 0, (p,m,j,l,tag)
            z = [[(y-x)%p for x,y in zip(r,s)] for r,s in zip(z,z[1:])]
        return q*(q+1)//2

    total = 0
    for n in range(1,top+1):
        z = [pol(n, -2*h*t) for t in range(q)]
        if n==1:
            s = [sum(x)%p for x in zip(*z)]
            assert s == [2*m%p]*q
            errs[n] = int(any(s))
        else:
            assert all(not any(row) for row in z)
        total += raises(z,n==1,('inside',n))
        z = [pol(n, c.start-2*h*t) for t in range(q)]
        total += raises(z,False,('start',n))
        z = [pol(n,c.end-2*h*t) for t in range(q)]
        assert z == [list(map(int,row))for row in c.units]
    print('N', N, 'through component weight', top, 'vanishings',total,
          'nontrivial internal correction',errs[1])
    clear()


def exhaustive(p,m):
    # In weight one the correct types are already necessary.
    ch = Chord(p,m)
    N, h, q = ch.N, ch.h, ch.q
    if p == 2:
        points = [2*j for j in range(N) if j%4]
        accepted = lambda k:(k//2)%2
    else:
        points = [j for j in range(2*N) if j%3]
        accepted = lambda k:k%2
    v = {x:[list(ch.B(1, x-2*h*c)) for c in range(q)] for x in points}
    # Work over Q and F_p separately.
    from flint import fmpq_mat, fmpq
    count = 0
    for a in points:
        for b in points:
            if a==b:
                continue
            M = [[x-y for x,y in zip(u,t)] for u,t in zip(v[b],v[a])]
            rank = fmpq_mat([[fmpq(x.numerator,x.denominator) for x in r] for r in M]).rank()
            predicted = accepted(a)!=accepted(b)
            assert (rank == q) == predicted
            assert (rank_mod(M,p) == q) == predicted
            count += predicted
    assert count == (4 if p == 2 else 8)*q*q
    print('N', N, 'good oriented pairs',count,'of',len(points)*(len(points)-1))
    clear()


if __name__ == '__main__':
    for p,mmax in ((2,6),(3,4)):
        for m in range(mmax+1):
            check(p,m,6)
    for p,mmax in ((2,3),(3,2)):
        for m in range(mmax+1):
            exhaustive(p,m)
