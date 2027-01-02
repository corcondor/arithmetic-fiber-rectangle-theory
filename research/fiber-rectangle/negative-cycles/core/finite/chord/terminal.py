"""Dyadic specialization for all terminal weights and all odd outer weights.

Three paths through the calculation:
  * direct 0/1 words (no conjectured binomial formula)
  * rank-one divided powers accumulated as polynomials in the prefix
  * explicit counts and the final congruence
Run with Python 3.10+, in the directory containing cyclic.py.
"""
from cyclic import direct_word, first, mask_parts, odd


def left(a, b, n):
    """b first, n copies of a. Includes b=a for the check."""
    assert a >= 3 and a & 1 and b >= 2
    A = 1 << a.bit_length()
    c = A - a
    x = b - 1
    j = n // 2
    if n & 1 and a & (x + 2*j*a):
        return 0
    t = (x - (2*j-1)*c)//A
    # t >= -j, so the only negative top argument can be -1.
    return int(((t+j-1) & j) == j)


def slot(a, b, n, i):
    z = odd(i, n) * left(a, b, n)
    if i:
        z ^= odd(i - 1, n - 1) * odd(a, a*n+b) * left(a, b, n-1)
    return z


def criterion(a, b, n):
    assert a != b and n > 0 and b & 1
    half = 1 << (a.bit_length()-1)
    return int(n == ((b-a) & -(b-a)) and ((b-a)//n+a) % half == 0)


def cross_small():
    h = direct_word()
    ct = 0
    for a in range(3, 30, 2):
        u = "X"*(a-1)+"Y"
        for b in range(2, 31):
            for n in range(1, 1+(95-b)//a):
                for i in range(n+1):
                    val = h(u*i + "X"*(b-1)+"Y" + u*(n-i))
                    assert slot(a, b, n, i) == val, (a,b,n,i,val)
                    ct += 1
    print("full binary words, all positions", ct)
    for b in range(2, 220):
        for n in range(112):
            assert left(3,b,n) == first(b-1,n)
    print("cyclic formula at 3", 218*112)


def cross_rank_one(a, m):
    # Original matrix equation for upper-right row f for positive prefix
    # powers only, f = upper-right of F. Coefficients in Z are bitsets.
    # p and q are for p'=s E p, q=E p. Subscript is divided degree.
    p = [1]
    q = [1]
    f = [[0] * a]
    ct = 0
    aux = []
    for k in range(m):
        # [FEpv]_top = q(t,Z) + sum_j f_j [z^(a-1-j)] q(t,z)
        u = q[k]
        for i in mask_parts(k):
            v = q[i] & ((1 << a)-1)
            while v:
                bit = v & -v
                u ^= f[k-i][a-bit.bit_length()]
                v ^= bit
        # The constant prefix is unused throughout this check.
        u &= ~1
        for n in range(k//a+1):
            x = k-a*n
            if x:
                expected = 0
                if n % 2 == 0:
                    expected = left(a,x+1,n)
                assert (u >> x) & 1 == expected, (a,k,n,x)
        assert not (u >> (k+1))
        aux.append(u)
        new = [0]*a
        for i in mask_parts(k):
            v = q[i] & ((1 << a)-1)
            while v:
                bit = v & -v
                new[bit.bit_length()-1] ^= aux[k-i]
                v ^= bit
        f.append(new)
        expect = 0
        for n in range(k//a+1):
            x = k-a*n
            if x:
                expect ^= left(a,x+1,n) << x
                ct += 1
        assert new[0] == expect, (a,k,new[0],expect)
        yes = odd(a-1,k)
        p.append(q[k+1-a] if yes else 0)
        q.append((q[k]<<1) ^ (p[k+1-a] if yes else 0))
    return ct


def check_congruence():
    ct = hits = reverse = 0
    for a in range(3, 80, 2):
        for b in range(3, 100, 2):
            if a == b:
                continue
            for n in [*range(1,33),48,63,64,96,127,128]:
                d = sum(slot(a,b,n,i) for i in mask_parts(n)) % 2
                assert d == criterion(a,b,n), (a,b,n,d)
                hits += d
                reverse += d * (a > b)
                ct += 1
    print("binomial combinations checked", ct, "nonzero", hits, "with b<a", reverse)
    for a,b in [(3,5),(3,7),(3,9),(3,35),(5,3),(5,7),(5,11),(7,5),
                (9,7),(9,5),(41,1681),(1681,41)]:
        n = (b-a)&(a-b)
        print("a,b",a,b,"depth",1+n if criterion(a,b,n) else "none")


def check_kernel():
    ct = 0
    for a in range(3, 32, 2):
        A = 1 << a.bit_length()
        c = A-a
        for l in range(1, 4 + A//c):
            L = l*a
            for s in range(2*A):
                vec = 0
                for i in range(L):
                    if i%a < (i//a-1)*c or a-1-i%a < (l-2-i//a)*c:
                        continue
                    vec ^= odd(i, s+i) * odd(L-1-i,s+L)
                assert vec == (l <= 2 or (s-c)%A >= (l-2)*c), (a,l,s)
                ct += 1
    print("kernel directly folded",ct)


if __name__ == "__main__":
    cross_small()
    check_kernel()
    ct = 0
    for a in range(3,66,2):
        ct += cross_rank_one(a,1024)
    print("rank-one first slots up to input length 1024",ct)
    check_congruence()
