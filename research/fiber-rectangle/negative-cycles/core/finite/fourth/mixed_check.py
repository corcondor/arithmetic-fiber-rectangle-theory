"""Independent companion check for the mixed witness, through depth 96.
Use the flow in the coefficient ring of dual numbers, in characteristic zero.
"""
from math import comb
from intervals import lie
from seeds import gap_polynomials, companion, jet


def a(m, k, excess):
    # First variation of K_A at a frequency k, inserting frequency m.
    return -4*m*m+(6-excess)*m*k+(excess-4)*k*k


def b(m, k):
    return sum(sign*(m**i*k**j*(m*(j-4)-k*(i-4)) +
                     k**i*m**j*(k*(j-4)-m*(i-4)))
               for sign,i,j in [(1,3,0),(-1,2,1)])


def flow(limit):
    # Frequency 1 and an infinitesimal component of frequency 5.
    u, y = [1], [1]
    for k in range(1, limit):
        x = sum(comb(k-1,j)*u[j]*u[k-1-j]*a(j+1,k-j,0)
                for j in range(k))*(k+1)
        assert x % 2 == 0
        u.append(x//2)
        y.append(sum(comb(k-1,j)*y[j]*u[k-1-j]*a(j+5,k-j,0)
                     for j in range(k))*(k+5))
    base, deriv = [], []
    for k in range(limit):
        x = sum(comb(k,j)*u[j]*u[k-j]*b(j+1,k-j+1) for j in range(k+1))
        assert x % 2 == 0
        base.append(x//2)
        deriv.append(sum(comb(k,j)*y[j]*u[k-j]*b(j+5,k-j+1) for j in range(k+1)))
    for r in range(1,limit+1):
        yield base[0], deriv[0]
        nxt, var = [], []
        for k in range(limit-r):
            t, v = base[k+1], deriv[k+1]
            for j in range(k+1):
                m, l = r+1+j, k-j+1
                t -= comb(k,j)*m*base[j]*u[k-j]*a(m,l,2)
                v -= comb(k,j)*((m+4)*deriv[j]*u[k-j]*a(m+4,l,2) +
                                m*base[j]*y[k-j]*a(m,l+4,2))
            nxt.append(t)
            var.append(v)
        base, deriv = nxt, var


def main():
    E = gap_polynomials()['E']
    K = companion(E)
    N = 92
    count = 0
    for (t, v), (s, raw, _) in zip(flow(N), lie(N)):
        assert raw % 2**(s-1) == 0
        g = raw//2**(s-1)
        assert t*(s+1) == -4*s*g
        if s%7 not in (2,3,4):
            continue
        r = s+4
        kh = 5*jet(K)*v-(s+1)*t*jet(K,s+1,2)
        h = -(r+1)*kh/(4*r)
        assert h.denominator == kh.denominator == 1 and h and g
        if s%7 == 2:
            assert kh%7 == g%7
        else:
            assert h%7 == (3 if s%7 == 3 else 1)*g%7
        count += 1
        print('r',r,'h',4*r+2,'G mod 7',g%7,'mixed mod 7',h%7,
              'companion mod 7',kh%7,'mixed digits',len(str(abs(int(h)))))
    print('Checked',count,'mixed witnesses through r =',N+4)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    main()

