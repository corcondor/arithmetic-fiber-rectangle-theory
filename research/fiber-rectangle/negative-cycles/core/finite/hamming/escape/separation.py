"""Adjacent critical-word exponents. Python 3.10+, standard library.
Usage: python separation.py. No depth cut-off. The only depth calculations
produce the complete bad sets for the finite collection of odd primes.
"""
from math import isqrt, prod
from fractions import Fraction

if not __debug__:
    raise SystemExit('Enable assertions')

P = (127, 241, 193, 257, 331, 211, 151, 97, 73, 109, 181, 313, 397)
PERIODS = (1680, 936, 1320, 432, 180)


def bad_set(p):
    """Compute L_(p+r) mod p. The factor 4^(m-1) is a unit."""
    assert p > 2 and all(p % i for i in range(2, isqrt(p)+1))
    n = 2*p-1
    w = [0, 1]
    g = [0, 1]
    for i in range(2, n+1):
        w.append(sum((1-2*j)*w[i-j]*g[j] for j in range(1, i)) % p)
        g.append(sum(j*w[i+1-j]*w[j] for j in range(1, i+1)) % p)
    for _ in range(2):
        g = [0] + [sum(j*w[i+1-j]*g[j] for j in range(1,i+1)) % p
                   for i in range(1,n+1)]
    # Nonnegative representatives. The bound precludes any carry between
    # adjacent coefficients in either W^3 or K D^2 g, K=W^3/x^2.
    assert (n+1)**2 * p**3 < 2**64
    def pack(seq):
        return int.from_bytes(b''.join(x.to_bytes(8,'little') for x in seq),'little')
    def unpack(x):
        b = x.to_bytes((x.bit_length()+7)//8,'little')
        return [int.from_bytes(b[8*i:8*i+8],'little') % p for i in range(n+1)]
    K = pack(unpack(pack(w)**3 >> 128))
    bad = []
    for m in range(1,n+1):
        if m >= p and not g[m]:
            bad.append(m-p)
        out = unpack(K * pack((i*i*a) % p for i,a in enumerate(g)))
        g = [((i-m)*g[i]+2*(i+1)*out[i]) % p for i in range(n+1)]
    if 0 not in bad: bad.insert(0, 0)  # Always allow r=0.
    assert p-1 in bad
    return bad


def phase_masks(T, s, bad):
    # c = (T/2)(39(T-s)+8k). A bad pair must have 4^b c = y-sTx,
    # x,y in B_p. The mask at k mod p has a bit for each admissible b.
    masks = {d: {} for d in PERIODS}
    for p, B in bad.items():
        order = next(j for j in range(1,p) if pow(4,j,p)==1)
        table = [0]*p
        targets = {(y-s*T*x) % p for x in B for y in B}
        for j in range(order):
            inv = pow((T//2)*pow(4,j,p), -1, p)
            for t in targets:
                k = ((t*inv-39*(T-s))*pow(8,-1,p)) % p
                table[k] |= 1 << j
        for d in PERIODS:
            if d % order == 0:
                mult = ((1 << d)-1)//((1 << order)-1)
                masks[d][p] = [a*mult for a in table]
    return masks


def separated(h, s, bad):
    T = 1 << h
    lo = 1+(T-s-8*max(s,0))//8
    hi = (9*T-s-8*min(s,0)-1)//8
    masks = phase_masks(T,s,bad)
    # First sieve modulo a product M, retaining a common phase mod 1680.
    # The first four primes already have product > 2^30.
    M, partial = 1, [(0,(1 << PERIODS[0])-1)]
    first = masks[PERIODS[0]]
    for p in P[:4]:
        assert p in first
        if M*p > hi-lo+1:
            break
        choices = [(x,u) for x,u in enumerate(first[p]) if u]
        inv = pow(M,-1,p)
        partial = [(a+M*((x-a)*inv % p),mask&u)
                   for a,mask in partial for x,u in choices if mask&u]
        M *= p
    rest = [(p,c) for p,c in first.items() if M % p]
    groups = [(d,list(masks[d].items())) for d in PERIODS[1:]]
    for a,mask in partial:
        for k in range(lo+(a-lo)%M,hi+1,M):
            u = mask
            for p,tab in rest:
                u &= tab[k%p]
                if not u:
                    break
            if not u:
                continue
            for d,group in groups:
                u = (1 << d)-1
                for p,tab in group:
                    u &= tab[k%p]
                    if not u:
                        break
                if not u:
                    break
            if u:
                return k
    return None


def main():
    bad = {p: bad_set(p) for p in P}
    for p in P:
        print(p,bad[p])
    assert len(set(P))==len(P)
    density=Fraction(prod(len(bad[p]) for p in P), prod(P))
    assert density == Fraction(829440,277928512947671346218971303493)
    print('CRT proportion of undetected residues',density)
    assert bad[127] == [0,126]
    assert all(c*pow(4,b,127)%127 not in {0,125,126}
               for b in range(7) for c in [43,47])
    print("A joint miss in the same exponent is excluded by 127.")
    for h in range(1,32):
        for s in (1,-1):
            k = separated(h,s,bad)
            assert k is None, (h,s,k)
    print('No pair survives with 1 <= gap <= 31.')


if __name__=='__main__':
    main()
