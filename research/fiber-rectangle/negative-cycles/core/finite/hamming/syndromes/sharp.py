"""Fixed-pole certificates for sharp.md. Python 3.10+, standard library.
Uses check_decoder.py for the Laurent multiplier and laurent.py for R.
"""
from math import comb
from laurent import expand
from check_decoder import coeff, val


def order(n, cap=22):
    return min(cap,val(n)) if n else cap


def sample(a, bits=22):
    # m_a = S^{-1}(a). The contraction gains at least one bit per step.
    mod = 1 << bits
    m = a
    for _ in range(bits):
        R = expand(bits,m)[0].get(0,0)
        t = (a+m*m*(m+1)*R) % mod
        if t == m:
            break
        m = t
    lam,_,M = coeff(m,bits)
    assert (m-lam//2-a)%mod == 0
    d = 2*a-1
    r = m-1
    j = sum(h*comb(r+i-d-1,i-d-1) for i,h in M.items() if i>d)%mod
    polar = (r*comb(r-1,d)*j)%mod
    assert polar % 2 == 0
    q = order(polar,bits)-1
    assert 5<=q<bits-1
    return (a,m,order(j),q,(m ^ (1<<q))%(2<<q))


def partial():
    from fractions import Fraction
    def binom(x,k):
        y=Fraction(1)
        for b in range(k):
            y*=Fraction(x-b,b+1)
        return y
    for r in range(1,11):
        for j in range(1,16):
            for x in (-1,2*r+1,2*r+2):
                assert binom(x-j,r) == binom(x,r)*(1+sum(
                    Fraction((-1)**(d+1)*r*comb(r-1,d)*comb(r+j-d-1,j-d-1),x-d)
                    for d in range(min(r,j))))
    print('Partial fractions PASS')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    partial()
    print('a m_a_mod_2^22 v(J) q_a tie_residue_mod_2^(q_a+1)')
    for a, expected in enumerate([5,6,12,11,10,13,17],1):
        t=sample(a)
        print(*t)
        assert t[3]==expected
    print('Fixed poles PASS')
