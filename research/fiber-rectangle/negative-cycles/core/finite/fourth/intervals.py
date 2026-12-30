"""Integer checks of the b=5 Lie specialization on the quadratic grid.

Python 3.10+, standard library only. Run python -B intervals.py [maximum depth].
For details see the interval derivation accompanying this script.
"""
from math import comb, factorial
from fractions import Fraction
from pathlib import Path
import sys


def leading(limit):
    """All interior points deleted by the squared-gap derivation."""
    g = [0, 1]
    for m in range(2, limit+1):
        value = -2*m*sum(comb(m-2, i-1)*g[i]*g[m-i] *
                         (i*(m-i)+2*(2*i-m)**2) for i in range(1,m))
        assert (-1)**(m-1)*value > 0
        g.append(value)
    return g


def lie(limit, b=5):
    """Yield (r, [x^(r-1)] F_r, [x^r] F_r) with repeated cut 3.

    h[p] at row n is the leading coefficient for D_A^p C_n on
    the length n+p interval. The powers are evaluated exactly.
    """
    if b<3 or b%2==0 or limit<1:
        raise ValueError('Require odd b >=3 and positive limit')
    g = leading(limit)
    d = b-1
    h = [m**d*g[m] for m in range(1,limit+1)]
    # Precompute the binomial factors times g. Entries in row p
    # are indexed by j, with the G interval of length p-j+1.
    coef = [[comb(p,j)*g[p-j+1] for j in range(p+1)] for p in range(limit-1)]
    for n in range(1,limit+1):
        yield n, h[0], -(4*(n-1)+d)*h[0]
        if n==limit:
            return
        nxt = []
        for p in range(limit-n):
            m = n+p+1
            s = h[p+1]
            for j,c in enumerate(coef[p]):
                i = n+j
                length = m-i
                s += (4*i*(2*m*m-length*length)+2*length*(b-5)*(m*m-length*length))*h[j]*c
            nxt.append(s)
        h = nxt


def main(limit=128):
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'third'))
    from higher import witness
    # Direct cut-polynomial deletion in the previous note.
    for b,depth in ((3,5),(5,10),(7,5)):
        for r,lead,second in lie(min(limit,depth),b):
            if r<2:
                continue
            old,outer = witness(r,3,b)
            assert old==(0,)*(r-1)+(lead,second)
            assert outer==(0,)*r+(2*(-1)**r*second,)
            if b==3:
                assert not lead
        print('Matched full grid through r =',min(limit,depth),'for b =',b)
    print('b = 5, repeated cut 3; h = 4r+2; weight = 3r+2')
    print('r   h   weight   [x^(r-1)]F   [x^r]F    [x^r]outer    cut on C_N')
    pos,neg,zeros=[],[],[]
    for r,lead,second in lie(limit):
        if r<2:
            continue
        (pos if lead>0 else neg if lead<0 else zeros).append(r)
        outer=2*(-1)**r*second
        cut=Fraction((-1)**r*factorial(r)*outer,r+1)
        assert cut==-Fraction(8*r*factorial(r)*lead,r+1)
        if r<=20 or r%32==0 or r==limit:
            print(r,4*r+2,3*r+2,lead,second,outer,cut,flush=True)
    print('Positive leading coefficients:',*pos)
    print('Negative leading coefficients:',*neg)
    print('Zero leading coefficients:',zeros)
    print('Nonzero:',len(pos)+len(neg),'of',limit-1)
    assert not zeros


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    main(int(sys.argv[1]) if len(sys.argv)>1 else 128)
