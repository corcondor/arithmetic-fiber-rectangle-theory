"""Exhaustive public examples for the serial product and short row tests."""
from itertools import product

def span(vectors):
    values = {0}
    for word in vectors:
        values |= {v ^ word for v in values}
    return values

def serial_case():
    one = (1 << 16) - 1
    x, y, z, w = [sum(((i >> k) & 1) << i for i in range(16)) for k in range(4)]
    F = span([one, x, y, z, w])
    h = (x & y) ^ (z & w)
    Z = F | {v ^ h for v in F}
    assert len(F) == 32 and len(Z) == 64
    nonconstant = F - {0, one}
    for b in nonconstant:
        for v in Z - F:
            assert v & (one ^ b)
    print("affine tests", len(nonconstant), "nonlinear words", len(Z - F))
    tests = independent = 0
    for u, v, a, b in product(nonconstant, nonconstant, F, nonconstant):
        p = u & v
        q = (p ^ a) & b
        tests += 1
        if p not in F and q not in F and (p ^ q) not in F:
            independent += 1
        assert p not in Z - F and q not in Z - F and (p ^ q) not in Z - F
    print("serial tuples", tests, "independent", independent)
    p, q, r = x & y, x & y & z, z & w
    assert len(span([one, x, y, z, w, p, q, r])) == 256
    assert p ^ r == h
    print("first new target at product", 3)

def local_case():
    tests = 0
    for size in range(1, 6):
        g = (1 << size) - 1
        for x, y in product(range(g + 1), repeat=2):
            # Per-group shifts of two factors and their product.
            possible = {((x ^ a) & (y ^ b)) ^ c
                        for a, b, c in product((0, g), repeat=3)}
            allowed = {(x & y) ^ t for t in span([x, y, g])}
            assert possible == allowed
            tests += 1
    print("local control pairs", tests)
    # A free row can still impose a constraint for a particular target.
    base, delta = 0b001, 0b100
    U = span([0b001])
    masks = (base, base ^ delta)
    for z in range(8):
        variations = {(m & z).bit_count() % 2 for m in masks}
        for u in U:
            assert (len(variations) == 1) == (((z ^ u) & delta).bit_count() % 2 == 0)
    print("fixed row test and representative independence PASS")

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    serial_case()
    local_case()
