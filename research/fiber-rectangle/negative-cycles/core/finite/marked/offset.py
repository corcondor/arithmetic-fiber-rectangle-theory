"""Two nonunit subsequences. Check their normalizations and simple roots."""
from math import factorial
from eigen import data, reverse, P


def vel(m, K):
    # G = 1 + phi_m(Theta+f U) U, U=K G.
    p = P
    f = 2*m*m*(m+1) % p
    u, h, g = [0], [0], [1]
    for i in range(1, 2*p+1):
        u.append(sum(g[j]*K[i-j] for j in range(i)) % p)
        h.append((i*u[i]+f*sum(u[j]*u[i-j] for j in range(1, i))) % p)
        hh = i*h[i]+f*sum(h[j]*u[i-j] for j in range(1, i))
        g.append(((-6*m*m-4*m)*u[i]+(6*m+2)*h[i]-2*hh) % p)
    return f, (u[p]-u[1]) % p, (u[2*p]-u[2]) % p


def main():
    p = P
    K = data(2*p, p)[0]
    w = [(r, *vel(r, K)) for r in range(1, p-1)]
    assert [r for r, f, d1, d2 in w if not d1] == [22, 38]
    print("r f delta_1 delta_2 sigma F0 F1(0) slope root root_mod_1681")
    mod = p**36
    k, beta, _, _ = data(2687, mod)
    for r, f, d1, d2 in w:
        if d1:
            continue
        sig = f*d2*pow(2, -1, p) % p
        assert sig
        def test(s, q, loss=0):
            m = r+p*(s+2*q)
            mul = factorial(m-1)
            v = 0
            while not mul % p:
                v += 1
                mul //= p
            assert q < p and m <= 2687
            cut = v-q+loss
            assert cut < 36
            power = p**(cut+1)
            L = reverse(m, power, k, beta)
            assert L % (p**cut) == 0
            den = mul*(m+1)*pow(4, m-1, p)*pow(sig, q, p)
            return L//(p**cut)*factorial(q)*pow(den, -1, p) % p

        const = test(0, 0)
        start = test(1, 0)
        lin = (test(1, 1)-start) % p
        root = -start*pow(lin, -1, p) % p
        assert const and lin
        digit = test(1, root, 1)
        lifted = (root-p*digit*pow(lin, -1, p)) % (p*p)
        assert (start, lin, lifted) == {22: (7, 19, 155), 38: (26, 10, 1621)}[r]
        print(r, f, d1, d2, sig, const, start, lin, root, lifted)


if __name__ == "__main__":
    main()
