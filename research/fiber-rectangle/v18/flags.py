"""Forward search in the quotient for the first recoverable pair.
Each Boolean function is a bitset. The constant belongs to F.
No circuit, competition data or third-party dependency is used in this file.
"""
def bits(n):
    while n:
        b = n & -n
        yield b.bit_length()-1
        n ^= b

def linear(rows, mask):
    v = 0
    for i in bits(mask):
        v ^= rows[i]
    return v

def insert(B, v, c=0, write=True):
    while v:
        j = v.bit_length()-1
        if j not in B:
            if write:
                B[j] = (v, c)
            break
        a, z = B[j]
        v ^= a
        c ^= z
    return v, c

def basis(rows):
    B = {}
    for i, v in enumerate(rows):
        insert(B, v, 1 << i)
    return B

def complete(rows, others):
    B = basis(rows)
    assert len(B) == len(rows)
    return list(rows) + [a for a in others if insert(B, a)[0]]

def canonical(rows):
    out = []
    for _, (a, _) in sorted(basis(rows).items()):
        for t in reversed(out):
            if a >> (t.bit_length()-1) & 1:
                a ^= t
        out.append(a)
    return tuple(out)

def extension(Z, X):
    # A dependency on products gives a vector in X intersect span(Z*Z).
    A, B = basis(X), basis(Z)
    E = []
    for j, u in enumerate(Z):
        for v in Z[:j]:
            r, c = insert(A, u & v)
            if not r:
                e = linear(X, c)
                if insert(B, e)[0]:
                    E.append(e)
    return E

def eligible(Z, pairs):
    A = basis(Z)
    return any(all(not insert(A, u, write=False)[0] for u in p) for p in pairs)

def search(F, R, X, pairs, limit):
    assert len(complete(R, F)) == len(R)
    D = basis(complete(R, X))
    assert len(D) == len(X) == len(basis(X))
    assert len(complete(R, (v for p in pairs for v in p))) == len(R)
    def project(u):
        r, c = insert(D, u, write=False)
        assert r == 0
        return c >> len(R)
    states = {(): F}
    summary = []
    for k in range(limit+1):
        nxt, reach, dims = {}, 0, set()
        for sig, Z in states.items():
            while True:
                A = {i:(a, 0) for i,(a, _) in basis(sig).items()}
                B = basis(Z)
                free, choices = [], []
                for u in extension(Z, X):
                    bit = 1 << len(choices)
                    r, c = insert(A, project(u), bit)
                    if r:
                        choices.append(u)
                    else:
                        a = u ^ linear(choices, c ^ bit)
                        if insert(B, a)[0]:
                            free.append(a)
                if not free:
                    break
                Z = Z + free
            assert canonical([project(v) for v in Z]) == sig
            dims.add(len(Z))
            reach += int(eligible(Z, pairs))
            if k == limit:
                continue
            for i in range(1, 1 << len(choices)):
                t = linear(choices, i)
                key = canonical([*sig, project(t)])
                assert len(key) == k+1
                if key not in nxt:
                    nxt[key] = Z + [t]
        summary.append((k, len(states), sorted(dims), reach))
        if reach or not nxt:
            break
        states = nxt
    return summary

if __name__ == '__main__':
    # Two extra quadratic coordinates suffice for a four-fold product.
    one = (1 << 16)-1
    a,b,c,d = [sum(((i >> j) & 1) << i for i in range(16)) for j in range(4)]
    F = [one, a, b, c, d]
    goal = a & b & c & d
    R = F + [goal]
    X = R + [a & b, c & d, a & c, b & d]
    pairs = [(goal, a)]
    result = search(F, R, X, pairs, 2)
    print(result)
    assert result[-1][0] == 2 and result[-1][-1] > 0
    # Independent check of all subspaces of the 4-dimensional quotient.
    subs = {()}
    for t in range(1,16):
        subs.update({canonical([*s, t]) for s in list(subs)})
    assert len(subs) == 67
    successes = []
    for s in subs:
        T = R + [linear(X[len(R):], t) for t in s]
        Z = F[:]
        while True:
            E = extension(Z, T)
            if not E:
                break
            Z += E
        if eligible(Z, pairs):
            successes.append(len(s))
    assert min(successes) == 2 and successes.count(2) == result[-1][-1]
    print('67 subspaces checked. Minimum: 2. Minimizers:', successes.count(2))
