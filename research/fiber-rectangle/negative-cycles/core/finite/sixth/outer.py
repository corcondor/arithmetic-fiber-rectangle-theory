"""Two further bands. Rational model and every small exception at t=3."""
from fractions import Fraction
from math import comb
from band import v, test, precompute


def main():
    for N in range(12,20):
        row = []
        for u in range(4):
            y = []
            for j in range(N+1):
                y.append(5+sum(Fraction(12,N-i)*comb(4*j+u,4*i+u)*y[i]
                               for i in range(j)))
            h = y[-1]
            e = v(abs(h.numerator))-v(h.denominator)
            row.append(e)
        assert row == [0 if N < 16 else -1]*4
        print("N =",N,"valuations",row)
    data = precompute(1280)
    for N in range(12,20):
        a = [test(n,data)[1] for n in range(N*64+8,(N+1)*64,16)]
        print("t = 3, N =",N,"valuations",a)
        assert a == [0 if N < 16 else -1]*4


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    main()
