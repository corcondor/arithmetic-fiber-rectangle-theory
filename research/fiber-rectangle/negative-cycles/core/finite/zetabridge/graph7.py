"""Exact 7-section count for second-digit recovery. Requires seven.py."""
from seven import Rat, red, product, exps, lead, initial, cartier49, cartier7, div7, frobenius_error
from flint import nmod_poly

if not __debug__:
    raise RuntimeError("Enable assertions")

d = exps[0]
X = Rat(red(product([max(i,0) for i in d]))*lead,
        red(product([max(-i,0) for i in d])))
J = X.euler()/X


def seed(e):
    # H=J*R of the second-digit formula.
    p, den = initial(0,e)
    for _ in range(2):
        p, den = cartier49(p, den)
    r, s = cartier49(p, den)
    A = Rat(red(div7(r)), red(product(s)))
    g, u = frobenius_error(0)
    l, w = cartier7(p*g,[x+y for x,y in zip(den,u)])
    B = Rat(red(l), red(product(w)))
    return A - (B/J).euler()


def canonical(f):
    return Rat(f.p/f.p.leading_coefficient(), f.q/f.q.leading_coefficient())


def key(f):
    return str(f.p), str(f.q)


def cartier(f):
    return Rat(nmod_poly((f.p*f.q**6).coeffs()[::7], 7), f.q)


def certify(e):
    states = [canonical(seed(e))]
    names = {key(states[0]): 0}
    transitions = []
    # Iterate over the growing list until all reachable nonzero states close.
    for state in states:
        assert state.q(0)
        row = []
        tmp = state
        for i in range(7):
            b = cartier(tmp)
            if b.p:
                c = canonical(b)
                if key(c) not in names:
                    names[key(c)] = len(states)
                    states.append(c)
                    assert len(states) <= 43
                row.append(names[key(c)])
            tmp = tmp/X
        transitions.append(row)

    def advance(vec):
        return [sum(vec[i] for i in row) for row in transitions]

    u = [int(bool(a.p(0))) for a in states]
    for _ in range(20):
        u = advance(u)
    assert min(u) > 0
    assert all(639253*a < 100000*b < 639254*a for a,b in zip(u,advance(u)))
    print(e, "states", len(states), "positive vector range", min(u), max(u),
          "ratio bounds OK")


for e in (29,37,38,39,43):
    certify(e)
