"""Local words for transfer.md. Python 3.10+, with assertions enabled."""
from functools import reduce
from operator import xor
from verify import dual, val, residue, syndrome, decode
from laurent import expand


def low_words():
    modulus = 1 << 24
    for m, _, terms in dual(89):
        if m not in (9, 41, 89):
            continue
        d = {9: 3, 41: 4, 89: 5}[m]
        values = [residue(a, d + 1) for a in terms]
        carry = total = 0
        print("m =", m)
        for j in range(d + 1):
            actual = {k for k, t in enumerate(values) if t >> j & 1}
            if j:
                signals = syndrome(actual, m.bit_length(), j)
                positions = decode(m, j, signals)
            else:
                positions = {1} if values[1] & 1 else set()
            assert positions == actual
            if m == 89 and j == 2:
                assert positions == {17, 25, 65, 73}
                assert reduce(xor, positions) == 0 and signals[24] == 1
                print("X2 =", sorted(positions), "XOR = 0, mask {3,4} = 1")
            new, bit = divmod(carry + len(positions), 2)
            print("j count carry_in bit carry_out:", j, len(positions), carry, bit, new)
            carry = new
            total += bit << j
        assert total == 1 << d == residue(sum(terms), d + 1)
        R = expand(24, m)[0].get(0, 0)
        T = (m - 2*m*m*(m+1)*R) % modulus
        r = m - 1
        N = r + T
        assert 2048 < T <= N < modulus-2048
        g = (r & T).bit_count()
        h = r.bit_count() + T.bit_count() - N.bit_count()
        b = max(val(x+i) for x in (T, N) for i in range(-2048, 2049))
        assert b <= 15 and h == {9:9,41:3,89:5}[m]
        assert min(val(t.numerator) for t in terms if t) == g
        print("T N max_order g h d d-h:", T, N, b, g, h, d, d-h)


def blocks():
    for t in range(1, 16, 2):
        R = expand(5, t)[0].get(0, 0)
        R4 = expand(5, t+4)[0].get(0, 0)
        assert R % 16 == 4 and (R4 - R) % 16 == 0
    pairs = []
    for v in range(16):
        count = [sum((x >> 3) == b == ((v+9*x) % 16 >> 3)
                     for x in range(16)) for b in (0, 1)]
        pairs.append(tuple(count))
    print("min choices for top pair 00 and 11:", min(a for a,b in pairs),
          min(b for a,b in pairs))
    assert all(min(pair) >= 3 for pair in pairs)
    def good(x, y):
        return any((x & y) >> j & 1 and (x ^ y) >> (j+1) & 1 for j in range(4))
    least = min(sum(good(x, (a*x+v) % 32) for x in range(32))
                for v in range(32) for a in (9, 25))
    print("minimum choices generating and propagating in 5 bits:", least)
    assert least >= 8 and 2**3 * 7**30 * 4 < 8**30
    assert 30*(3*2**24+60*70)*2**32 < 2**66
    print("block and tail constants PASS")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    low_words()
    blocks()
