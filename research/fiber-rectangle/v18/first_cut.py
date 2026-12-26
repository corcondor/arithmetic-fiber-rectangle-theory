"""Exhaustive checks of the fixed-order identities. Python 3.10+, no inputs."""
from itertools import product

def plus(L, R):
    return frozenset(x ^ y for x in L for y in R)

def dim(L):
    d = len(L).bit_length() - 1
    assert len(L) == 1 << d
    return d

def spaces(n):
    known = {frozenset({0})}
    for x in range(1, 1 << n):
        known |= {plus(L, {0, x}) for L in known}
    return known

def check(n):
    pool = spaces(n)
    triples = outside = profiles = 0
    for L, R in product(pool, repeat=2):
        V = plus(L, R)
        z = dim(L & R)
        for D in pool:
            gain = dim(plus(L, D) & R) - z
            correction = dim(plus(V, D)) - dim(V)
            assert gain == dim(D) - dim(D & L) - correction
            triples += 1
            outside += bool(correction)
    flag = [set(range(1 << i)) for i in range(n + 1)]
    for P in pool:
        # Produce a basis adapted to this coordinate flag.
        chain = [frozenset({0})]
        for x in sorted(P):
            if x not in chain[-1]:
                chain.append(plus(chain[-1], {0, x}))
        assert chain[-1] == P
        costs = {D: tuple(dim(D) - dim(D & L) for L in flag)
                 for D in pool if D <= P}
        dims = [dim(P & L) for L in flag]
        for slack in product(range(n + 1), repeat=n + 1):
            predicted = min([dim(P)] + [r + s for r, s in zip(dims, slack)])
            found = max(dim(D) for D, c in costs.items()
                        if all(x <= s for x, s in zip(c, slack)))
            assert found == predicted
            assert all(x <= s for x, s in zip(costs[chain[predicted]], slack))
            profiles += 1
    print(n, len(pool), triples, outside, profiles, 'PASS')

if __name__ == '__main__':
    for n in (2, 3, 4):
        check(n)
