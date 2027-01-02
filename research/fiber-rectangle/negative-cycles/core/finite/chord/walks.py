"""Check the Lax walk formula, support and an independent integral bit.
No dependencies except the neighboring cyclic.py.
"""
from cyclic import direct_word, mask_parts
from itertools import product
from math import comb


def powers(n):
    return [1 << i for i in reversed(range(n.bit_length())) if n >> i & 1]


def supported(w, d):
    if w < 2 or d < 1:
        return False
    n = w // 2
    B, q = powers(n), powers(d)
    return (len(q) <= len(B) and all(i <= j for i, j in zip(q, B))
            and (d-1).bit_count() <= (n.bit_count()-1 if w%2 else (n-1).bit_count()))


def sh(w, d):
    """Find a word by splitting into weight pieces, using only the graph."""
    if d == 1:
        return 'X'*(w-1)+'Y'
    n = w//2
    P, *rest = powers(n)
    if not rest:
        assert w == 2*P and d & (d-1) == 0 and d <= P
        return 'X'*(w-d)+'Y'*d
    b = 1 << ((d-1).bit_length()-1)
    u = sh(2*P,b)[:-1]
    v = sh(w-2*P,d-b)[1:]
    return u+('XY' if path(u+'XY'+v) else 'YX')+v


def path(word):
    y = 0
    levels = {0: 1}
    w = len(word)
    for i, x in enumerate(word,1):
        y += (x == 'Y')
        if i & w != i:
            continue
        src = 0
        for j in mask_parts(i):
            if j != i:
                src ^= levels[j]
        t, q = 0, 1
        while q <= y:
            t ^= src << q
            q *= 2
        levels[i] = t & ((1 << (y+1)) - 1)
    return levels[w] >> y


def walk(word):
    """Independent Laurent walk with nearest-neighbor moves."""
    w = len(word)
    pivot = 1 << w
    v = {i: pivot for i in mask_parts(w) if i}
    for i, l in enumerate(word,1):
        if l == 'Y':
            for j in v:
                v[j] = (v[j] >> 1) ^ (v[j] << 1)
        if i in v:
            a = v.pop(i) & -(2*pivot)
            for j in v:
                if i & j == i:
                    v[j] ^= a
    return a.bit_count() % 2


def check_full(limit):
    h = direct_word()
    a = b = 0
    for w in range(2,limit+1):
        occurs = set()
        ones = 0
        for middle in product("XY",repeat=w-2):
            W = 'X'+''.join(middle)+'Y'
            t = h(W)
            assert t == walk(W) == path(W), W
            a += 1
            if t:
                occurs.add(W.count('Y'))
                ones += 1
            for i in range(2,w-1):
                if W[i-1:i+1] != 'XY':
                    continue
                U, V = W[:i-1], W[i+1:]
                diff = t ^ h(U+'YX'+V)
                assert diff == (comb(w,i)*h(U+'Y')*h('X'+V))%2
                b += 1
        assert occurs == {d for d in range(1,w) if supported(w,d)}
        print('w',w,'ones',ones,'supported',*sorted(occurs))
    print('word triples',a,'adjacent pairs',b)


def check_support(limit):
    # Every unordered pair of depths in each no-carry split, packed.
    D = [0,0]
    total = 0
    for w in range(2,limit+1):
        c = 0
        for d in range(1,w//2+1):
            if w%2 and not d%2:
                continue
            r = (d-1)//2
            if not r & (w//2-d):
                c |= 1 << d
        for i in mask_parts(w):
            if not 1 < i < w-i:
                continue
            p = D[i]
            while p:
                a = p & -p
                c |= D[w-i] << (a.bit_length()-1)
                p ^= a
        D.append(c)
        target = 0
        for d in range(1,w//2+1):
            if supported(w,d):
                target |= 1 << d
            total += 1
        assert c == target, (w,c^target)
    print('direct support recursion, last weight',limit,'comparisons',total)
    for r in range(2,41):
        if supported(3*r+2,r):
            w = sh(3*r+2,r)
            assert path(w) == walk(w) == 1
    print('3r+2 supported through r=64',*[r for r in range(1,65) if supported(3*r+2,r)])


def top(t):
    """v for (3,5), in order of cutting. Ordinary arguments."""
    def delete(t,k):
        if t[-1] == k:
            yield t[:-1], 1
        for i,(a,b) in enumerate(zip(t,t[1:])):
            if a+b <= k:
                continue
            f = (-1)**(a-1)*comb(k-1,a-1)-(-1)**(b-1)*comb(k-1,b-1)
            if f:
                yield t[:i]+(a+b-k,)+t[i+2:], f

    r = len(t)
    V = []
    for i in range(r):
        v = {t:1}
        for k in [3]*i+[5]+[3]*(r-1-i):
            e = {}
            for w, f in v.items():
                for b, u in delete(w,k):
                    e[b] = e.get(b,0)+u*f
            v = {w:c for w,c in e.items() if c}
        V.append(v.get((),0))
    return V


def index(w):
    return tuple(len(i)+1 for i in w[:-1].split("Y"))


def vanish():
    for r in range(1,10):
        w = 3*r+2
        if not supported(w,r):
            continue
        h = direct_word()
        terms = [(3,)*i+(5,)+(3,)*(r-1-i) for i in range(r)]
        def word(t):
            return ''.join('X'*(i-1)+'Y' for i in t)
        bits = [h(word(t)) for t in terms]
        assert all(top(t) == [(-5*int(j==i) if i<r-1 else (1 if j==r-1 else 6))
                             for j in range(r)] for i,t in enumerate(terms))
        tests = [sh(w,r)]
        if r <= 3:
            tests = ['X'+''.join(t)+'Y' for t in product("XY", repeat=w-2)
                     if t.count('Y')==r-1]
        for W in tests:
            V = top(index(W))
            coeff = [v-6*V[-1] for v in V[:-1]]+[-5*V[-1]]
            if (5*h(W)+sum(i*j for i,j in zip(coeff,bits)))%2:
                for j,v in enumerate(V):
                    assert 5*v+sum(c*top(t)[j] for c,t in zip(coeff,terms)) == 0
                print('kernel r',r,index(W),V,'coeff',coeff,'bits',bits)
                break
        else:
            print('no new bit r',r)


if __name__ == "__main__":
    check_full(16)
    check_support(1024)
    vanish()
