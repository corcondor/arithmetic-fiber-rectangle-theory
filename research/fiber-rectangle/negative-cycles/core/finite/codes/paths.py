"""Path averages for a binary code C and a coset C+v.

F_q = E_pi prod_{t=1}^{N-1} t(N-t)/(t(N-t)+S_t),  S_t = partial sums of the charges
q_j = s.T_j in a uniformly random order; N - |C| common columns have charge 0.

Checks (1) the first power-sum difference against the dual-code formula
           Delta P_d(s) = d! * 2|C| * sum_{w in C^perp, |w|=d, w.v=1} chi_w(s);
       (2) N^k log(F_C/F_{C+v}) against the logistic cumulant 2 zeta(k)/k * Delta P_k,
           k the least even degree with Delta P_k != 0, and the vanishing of the odd order.
"""
from decimal import Decimal as D, getcontext
from itertools import product
from math import factorial, pi
getcontext().prec = 50
ZETA = {2: pi**2 / 6, 4: pi**4 / 90, 6: pi**6 / 945}

def F(charges, N):
    cnt = {}
    for q in charges: cnt[q] = cnt.get(q, 0) + 1
    cnt[0] = cnt.get(0, 0) + N - len(charges)
    vals = sorted(cnt)
    n = [cnt[v] for v in vals]
    layer = {tuple(0 for _ in vals): D(1)}
    for t in range(1, N + 1):
        new, rem = {}, N - t + 1
        for st, w in layer.items():
            for i in range(len(vals)):
                left = n[i] - st[i]
                if left:
                    s2 = st[:i] + (st[i] + 1,) + st[i + 1:]
                    new[s2] = new.get(s2, D(0)) + w * left / rem
        if t < N:
            for st in new:
                den = t * (N - t) + sum(k * v for k, v in zip(st, vals))
                assert den > 0
                new[st] = new[st] * (t * (N - t)) / den
        layer = new
    return sum(layer.values())

def chi(w, u):
    r = 1
    for a, b in zip(w, u):
        if a: r *= b
    return r

def dot(a, b): return sum(x * y for x, y in zip(a, b))

def run(name, h, C, v, s, Ns):
    assert sum(s) == 0
    dual = [w for w in product([0, 1], repeat=h) if all(dot(w, c) % 2 == 0 for c in C)]
    odd = [w for w in dual if dot(w, v) % 2]
    d = min(sum(w) for w in odd)
    pm = lambda c: tuple(1 - 2 * x for x in c)
    q0 = [dot(s, pm(c)) for c in C]
    q1 = [dot(s, pm(tuple((a + b) % 2 for a, b in zip(c, v)))) for c in C]
    dP = [sum(x**k for x in q0) - sum(x**k for x in q1) for k in range(h + 1)]
    pred = factorial(d) * 2 * len(C) * sum(chi(w, s) for w in odd if sum(w) == d)
    assert dP[:d] == [0] * d and dP[d] == pred
    k = next(k for k in range(2, h + 1, 2) if dP[k])
    lim = 2 * ZETA[k] / k * dP[k]
    print(f"{name}; s = {''.join('+' if x > 0 else '-' for x in s)}")
    print(f"  d = {d}, Delta P_d = {dP[d]} (dual-code formula agrees); least even degree k = {k}, Delta P_k = {dP[k]}")
    print(f"  logistic prediction  lim N^{k} log(F_C/F_C+v) = 2 zeta({k})/{k} * Delta P_{k} = {lim:.4f}")
    for N in Ns:
        L = (F(q0, N) / F(q1, N)).ln()
        extra = f"   N^{d} log = {float(L) * N**d:+.4f}" if d != k else ""
        print(f"    N = {N:4d}   N^{k} log = {float(L) * N**k:+.4f}{extra}", flush=True)

if __name__ == "__main__":
    Ns = [40, 80, 160]
    E = [c for c in product([0, 1], repeat=4) if sum(c) % 2 == 0]
    run("even-weight code, h = 4 (parity family)", 4, E, (1, 0, 0, 0), (1, 1, -1, -1), Ns)
    gens = [(1,1,1,1,0,0,0,0),(0,0,1,1,1,1,0,0),(0,0,0,0,1,1,1,1),(1,0,1,0,1,0,1,0)]
    H = sorted({tuple(sum(k * g[i] for k, g in zip(co, gens)) % 2 for i in range(8))
                for co in product([0, 1], repeat=4)})
    for s in [(1,1,1,1,-1,-1,-1,-1), (1,1,1,-1,1,-1,-1,-1)]:
        run("extended Hamming [8,4,4]", 8, H, (1,0,0,0,0,0,0,0), s, Ns)
    G = [c for c in product([0, 1], repeat=6)
         if dot(c, (1,1,1,0,0,0)) % 2 == 0 and dot(c, (0,0,1,1,1,0)) % 2 == 0]
    for s in [(1,1,-1,1,-1,-1), (1,-1,1,-1,1,-1)]:
        run("dual <111000, 001110>, h = 6 (odd first weight)", 6, G, (1,0,0,0,0,0), s, Ns)
    print("OK")
