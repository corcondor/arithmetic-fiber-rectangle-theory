"""Finite arithmetic for poles.md. Python 3.10+, with assertions enabled.
Uses sibling laurent.py and check_decoder.py from the companion note.
"""
from math import comb
from fractions import Fraction
from check_decoder import coeff, val
from laurent import expand


def small():
    for x in range(16):
        R = expand(4, x)[0].get(0, 0)
        assert R % 8 == 4
        lam, p, M = coeff(x, 4)
        assert lam == (2*x*x*(x+1)*expand(p,x)[0].get(0,0)) % (1 << p)
        a = 12 if x % 4 == 1 else 4
        assert [M.get(i, 0) for i in range(1, 6)] == [12,a,a,8,8]
        assert max(M) <= 5
        k1 = (a*(1+x) + 8*(comb(x+1,2)+comb(x+2,3))) % 16
        k3 = 8*(1+x) % 16
        assert k1 == (4, 8, 4, 0)[x % 4]
        assert k3 == (8, 0)[x % 2]
    print("All 16 parameter classes: R mod 8, M_i at positive indices mod 16 PASS")


def partial_fractions():
    # Polynomial form, including evaluation at the apparent poles.
    for r in range(13):
        for i in range(16):
            for n in range(r+1):
                b0 = comb(n, r)
                lhs = (comb(n-i, r) if n>=i else (-1)**r*comb(i-n+r-1, r))
                rhs = b0
                for d in range(min(i,r)):
                    coeff_d = (-1)**(d+1)*(d+1)*comb(r,d+1)*comb(r+i-d-1,i-d-1)
                    if n==d:
                        # Product (n-k) over k!=d divided by r!
                        den = (-1)**(r-1-d)*r*comb(r-1,d)
                        rhs += Fraction(coeff_d, den)
                    else:
                        rhs += Fraction(coeff_d * b0, n-d)
                assert lhs == rhs
    print("Polynomial partial fractions, including singular specializations PASS")


def inverse_pole(d, bits):
    # Lift the unique m satisfying m - lambda/2 = (d+1)/2, one bit at a time.
    x = (d+1)//2
    for k in range(1, bits+1):
        R = expand(k,x)[0].get(0,0)
        x = ((d+1)//2 + x*x*(x+1)*R) % (1 << k)
    R = expand(bits,x)[0].get(0,0)
    assert (x - x*x*(x+1)*R - (d+1)//2) % (1 << bits) == 0
    return x


def residues():
    for d, prediction in ((1,6),(3,7),(5,13),(7,12),(9,11),(11,14)):
        x = inverse_pole(d, 15)
        assert x >= d+2
        _, _, M = coeff(x, 15)
        K = sum(c*comb(x-1+i-d-1, i-d-1) for i,c in M.items() if i>d)
        rho = ((d+1)*comb(x-1,d+1)*K) % 32768
        assert val(rho)==prediction
        print("d, center mod 32768, residue mod 32768, valuation:",d,x,rho,prediction)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    small()
    partial_fractions()
    residues()
