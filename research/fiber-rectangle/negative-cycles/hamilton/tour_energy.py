"""First change of a ground energy. Two calculations using exact fractions.
Run python -B tour_energy.py, with tour_groups.py beside this file.
"""
from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from math import gcd
from tour_groups import family, ordered, tours


def state_graph(H, r):
    # Actual reachable states in (Z/r)^E, without a rank or spectrum formula.
    mark = 0
    zero = (0,)*len(H[0])
    states = {zero: 0}
    queue = deque([zero])
    weight, arcs = [], []
    while queue:
        x = queue.popleft()
        assert len(weight) == states[x]
        weight.append(sum(a != 0 for a in x))
        row = Counter()
        for j, t in enumerate(H):
            for s in (-1, 1):
                y = tuple((a+s*b) % r for a, b in zip(x, t))
                if y not in states:
                    states[y] = len(states)
                    queue.append(y)
                row[states[y], s*(j == mark) % r] += 1
        arcs.append([(j, a, b) for (j, a), b in row.items()])
    return weight, arcs


def series(H, r, top):
    # In the group ring of the marked phase track t in Z/r separately.
    # Use H0 - z*(sum of directed shifts), finally lambda = 2*z.
    weight, arcs = state_graph(H, r)
    psi = [{(0, 0): F(1)}]
    ene = [F(0)]
    for l in range(1, top+1):
        v = defaultdict(F)
        for (i, t), p in psi[l-1].items():
            for j, u, b in arcs[i]:
                v[j, (t+u) % r] += p if b == 1 else p*b
        phase = [v.pop((0, t), F(0))/2**l for t in range(r)]
        if any(phase[1:]):
            return len(weight), l, phase
        if l == top:
            break
        ene.append(-phase[0]*2**l)
        for j in range(1, l):
            if ene[j]:
                for key, p in psi[l-j].items():
                    v[key] += ene[j]*p
        psi.append({(i, t): p/weight[i] for (i, t), p in v.items() if p})
    return len(weight), None, None


def shortest(H, r, g):
    # Independent sum over all geodesics. Each step changes a single
    # tour count along a shortest arc. For g=2 the two directions can
    # be chosen independently for each tour.
    h, d, m = len(H), r//g, len(H[0])
    shifts = tuple((-1)**(i//2+i%2) for i in range(h))
    signs = (1,) if g == 2 else (-1, 1)
    total = F(0)
    for orient in signs:
        current = {(0,)*h: F(1)}
        for step in range(1, d*h+1):
            nxt = defaultdict(F)
            for x, p in current.items():
                for j, t in enumerate(x):
                    # When directions meet at a half turn, count both edges.
                    if abs(t) == d:
                        continue
                    options = (-1, 1) if g == 2 and not t else (
                        (1 if t > 0 else -1) if t else orient*shifts[j],)
                    for s in options:
                        val = t+s
                        if g == 2 and abs(val) == d:
                            val = d
                        nxt[x[:j]+(val,)+x[j+1:]] += p
            if step != d*h:
                for x in nxt:
                    w = sum(sum(c*T[j] for c, T in zip(x, H)) % r != 0
                            for j in range(m))
                    assert w > 0
                    nxt[x] /= w
            current = nxt
        assert len(current) == 1
        total += sum(current.values())
    return total/2**(d*h)


def run(q, r, top=0):
    H = ordered(q, tours(family(q)))
    g = gcd(q, r)
    L = len(H)*(r//g)
    states, l, a = series(H, r, L if g > 1 else top)
    assert states == r**len(H)//g
    if g == 1:
        assert l is None
        print("q", q, "r", r, "states", states, "no change through", top)
        return
    assert l == L and {i for i in range(1, r) if a[i]} == {r//g, r-r//g}
    assert a[1:] == a[:0:-1]
    coef = sum(a[1:])
    assert coef == shortest(H, r, g) and coef > 0
    # 1 - cos(2*pi/g) for g = 2, 3 or 4.
    gap = coef * {2: 2, 3: F(3, 2), 4: 1}[g]
    print("q", q, "r", r, "states", states, "first order", l, "A", coef,
          "leading gap", gap)


if __name__ == "__main__":
    run(2, 2)
    run(3, 2, 10)
    run(2, 3, 9)
    run(3, 3)
    run(4, 2)
    run(2, 4)
    print("Series and shortest paths agree.")
