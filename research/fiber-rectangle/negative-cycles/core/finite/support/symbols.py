"""Independent certificate via brackets of leading shift symbols.

Compare the *polynomial* certificate from grid.py at 27 by 9 different
integer arguments. These auxiliary arguments are not physical depths.
Run python -B symbols.py with SymPy and the adjacent fourth/ directory.
"""
from functools import cache
from pathlib import Path
import sys
from grid import A, E, P, Q, COEFF, SCALE, evaluate, length, ad
from detect import tables, witness

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'fourth'))
from seeds import gap_polynomials, verify_lie

EPOLY = gap_polynomials()['E']
UNIT = (1, 0)


@cache
def offset(t):
    if isinstance(t, str):
        return 0 if t in (A,E) else int(t)-2
    return sum(map(offset,t))


@cache
def exceptional(args):
    # Left Dynkin bracketing of the gap polynomial. Three factors of 2
    # from commutators, divided by the Dynkin length four.
    total = 0
    for h,c in EPOLY:
        m,e = args[0]
        q = e-4+h[0]
        u = 2*c*m**h[0]
        for (n,d),p in zip(args[1:],h[1:]):
            v = d-4+p
            u *= n**p*(m*v-n*q)
            m += n
            q += v+2
        total += u
    return total


def mode(f, args):
    return sum(v[0] for v in args), offset(f)+sum(v[1] for v in args)-2


def insert(f, g, args):
    out = 0
    a, b = length(f), length(g)
    for j in range(b):
        part = args[j:j+a]
        m,q = mode(f, part)
        n,d = args[j+a]
        merged = m+n, q+2+d
        # The merged input inherits extra offset q+2, not just frequency.
        v = 2*(m*(d-4)-n*q)
        out += v*symbol(f,part)*symbol(g,args[:j]+(merged,)+args[j+a+1:])
    return out


@cache
def symbol(t, args):
    if t == E:
        return exceptional(args)
    if isinstance(t,str):
        return args[0][0]**(2 if t == A else int(t))
    f,g = t
    k = length(g)
    left, right = args[:k], args[k:]
    m,q = mode(g,left)
    n,d = mode(f,right)
    v = 2*(m*d-n*q)*symbol(g,left)*symbol(f,right)
    return insert(f,g,args)-insert(g,f,args)+v


def combo(args, tail=None):
    return sum(c*symbol(t if tail is None else (t,tail),args)
               for c,t in zip(COEFF, (P,Q)))


def response(r,s):
    return sum(combo((UNIT,)*i+((r+1,2*s),)+(UNIT,)*(8-i)) for i in range(9))


def main():
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    verify_lie(EPOLY)
    tab = tables()
    T, exceptional_seeds = tab
    assert combo((UNIT,)*9) == 0
    for n,L in exceptional_seeds.items():
        assert symbol(ad(n-4,E), (UNIT,)*n) == L
    print('Dynkin expansion and nine depth-four seed extensions agree')
    for r in range(-28,-1):
        for s in range(-9,0):
            assert response(r,s) == SCALE*r*(r+10)*evaluate(T,r,s), (r,s)
        symbol.cache_clear()
        exceptional.cache_clear()
    print('leading symbols equal the grid polynomial on 27 x 9 disjoint arguments')
    count = 0
    for r,s in [(1,0), (1,1), (2,1), (3,1), (4,0), (4,3), (5,1), (6,2)]:
        f = ad(r-1,str(2*s+2)) if s else (A if r == 1 else E)
        L = symbol(f,(UNIT,)*r)
        direct = combo((UNIT,)*(9+r),f)
        assert direct == L*2*(4*r+2*s-2)*response(r,s)
        if s or r == 4:
            assert direct == witness(r+9,4*(r+9)+2*s,tab)[1]
        print('depth and excess parameter before bracketing; resulting L',r,s,direct)
        count += 1
    print('full brackets checked',count)


if __name__ == '__main__':
    main()
