"""Exact dyadic certificate. Requires python-flint (tested on version 0.9.0).
The variable of every polynomial below is w=1-z.
"""
from math import gcd
from flint import fmpz_mod_poly_ctx


def exponent(n, bits):
    """Return E(n) modulo 2**bits, n=0 or 32."""
    modulus = 2**bits
    ctx = fmpz_mod_poly_ctx(modulus)
    w = ctx([0, 1])
    z = 1-w
    inv = ctx([1 << i for i in range(bits)])
    assert (1-2*w)*inv == 1

    def dx(p):
        return p.derivative()*inv

    def step(A):
        W = z*A
        V = W*dx(W)
        return w + A*(V - 2*z*w*dx(V))

    A = ctx([1])
    for _ in range(2*bits+2):
        new = step(A)
        if new == A:
            break
        A = new
    else:
        raise AssertionError('A did not stabilize')
    assert A(1) == 1
    A3 = A**3
    J = z*A3
    m = n-1
    f = (2*m*m*n) % modulus
    offset = 12 if f else 0
    G = w**offset
    # At iteration i, store G_old as w^(offset+2i-2) G_old.
    # The bound on Laurent supports is checked by exact divisions.
    for i in range(1,bits+2):
        power = offset+2*i
        def D(p):
            return z*inv*(w*p.derivative() - (power)*p)

        U = J*G
        V = D(U)
        H = (3*m*m+2*m)*U - (3*m+1)*V + D(V)
        if f:
            extra = 2*f*U*(3*V-(3*m+1)*U)
            if (2*f*f) % modulus:
                extra += (2*f*f*U**3).right_shift(power)
                assert not (2*f*f*U**3).truncate(power)
            assert not extra.truncate(power)
            new = w**(power) - 2*H - extra.right_shift(power)
        else:
            new = w**(power) - 2*H
        if new == G.left_shift(2):
            break
        G = new
    else:
        raise AssertionError('G did not stabilize')
    c = int((A3*G*(1-2*w))[power])
    return (2*m*m*c-1) % modulus


def main():
    a0 = exponent(0,10)
    a1 = exponent(32,10)
    assert (a0,a1) == (231,743)
    assert (a1-a0)//32 == 16
    print('E(0), E(32) mod 1024 =',a0,a1,flush=True)
    eta = exponent(0,512)
    assert eta % 1024 == a0
    print('E(0) mod 2^512 =',eta)
    q = 29117171772694887090689796124387953500608376534044998680864493947986052274955
    r = 17638070669561763663945543654201480877894649668517343358527847807145204931309
    assert q > 10**76 and 0 < r < q and gcd(q,r)==1
    assert q*eta % 2**512 == r
    assert (q+r)*10**76 < 2**512
    print('Rational certificate PASS')
    assert 2**507*10**76 < 10**1153
    print('Small-index overlap PASS')


if __name__ == '__main__':
    main()
