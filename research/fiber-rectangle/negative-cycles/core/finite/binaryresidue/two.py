"""Reduced coordinate calculation for two.md. No third-party packages."""
from digits import jets
from series import val


def product(p, q):
    """F_2[T] represented by bit masks."""
    z = 0
    while q:
        v = (q & -q).bit_length()-1
        z ^= p << v
        q ^= 1 << v
    return z


def power(p, n):
    r = 1
    while n:
        if n & 1:
            r = product(r,p)
        p = product(p,p)
        n >>= 1
    return r


def bits(p):
    return [i for i in range(p.bit_length()) if p >> i & 1]


def order(p):
    return (p & -p).bit_length()-1


def run():
    a = jets(105,95)
    # The coefficient of mu^(j+3) mod pi after dividing by pi^5
    # has pi-order 8+8*val(a_j)-7*(j+3)-5.
    # The mu^(j+2) term has order larger by 7.
    observed = []
    for j,r in enumerate(a[1:],1):
        if 7*j+18 >= 8*95:
            break
        h = 8+8*val(r)-7*(j+3)-5
        assert h >= 0
        if h == 0:
            observed.append(j+3)
    print("jet of scaled Y, known degrees through",j+2)
    print("nonzero exponents",*observed)
    assert observed == [21,37,69,85]

    extent = 4096
    mask = (1 << (extent+1))-1
    f = sum(1 << n for n in range(extent+1) if not n & (2*n))
    assert ((power(f,3) << 1) ^ f ^ 1) & mask == 0
    y = (power(f,16) ^ 1) << 5
    assert bits(y & ((1 << (j+3))-1)) == observed
    assert ((power((1 << 5) ^ y,3) << 6) ^ y) & mask == 0
    print("two reduced cubic identities through degree",extent)

    # t is now the polynomial variable. X=A/t^3, Y=B/t^15.
    t = 2
    A, B = t ^ 1, power(t ^ 1,21)
    assert B == product(power(A,5),1 ^ power(t,16))
    # Clear t^63 in X^6 (X^5 + Y)^3 + Y.
    assert product(power(A,6),power(power(A,5) ^ B,3)) == (B << 48)
    def orders(num,den_exp):
        return order(num)-den_exp,den_exp-(num.bit_length()-1)
    assert orders(A,3) == (-3,2)
    assert orders(B,15) == (-15,-6)
    print("orders at zero and infinity",orders(A,3),orders(B,15))
    print("parametrization after clearing t^63 OK")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    run()
