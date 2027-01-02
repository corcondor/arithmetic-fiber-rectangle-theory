"""Negative cycle counts for the signed graph of a code C and of a coset C+v.
Rows: pairwise negative.  Columns: pairwise positive.  Row i - column u: sign u_i.
Checks  Delta b_j = 0 (j < 3d/2)  and  Delta b_{3d/2} = (d-1)!(d/2-1)!/2 * sum_{|w|=d} hat Delta(w)."""
from itertools import product
from math import factorial
import sys

def graph(h, cols):
    n = h + len(cols)
    sg = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i == j: continue
            if i < h and j < h: sg[i][j] = -1
            elif i >= h and j >= h: sg[i][j] = 1
            elif i < h: sg[i][j] = cols[j - h][i]
            else: sg[i][j] = cols[i - h][j]
    return n, sg

def negcycles(h, cols, J):
    n, sg = graph(h, cols)
    neg = [0] * (J + 1)
    used = [False] * n
    def dfs(start, v, length, sign):
        for w in range(start + 1, n):
            if used[w]: continue
            s2 = sign * sg[v][w]
            if length + 1 >= 3 and s2 * sg[w][start] < 0:
                neg[length + 1] += 1
            if length + 1 < J:
                used[w] = True
                dfs(start, w, length + 1, s2)
                used[w] = False
    for st in range(n):
        used[st] = True
        dfs(st, st, 1, 1)
        used[st] = False
    return [x // 2 for x in neg]      # each cycle found in both directions

def case(name, h, C, v, J):
    pm = lambda c: tuple(1 - 2 * x for x in c)
    c0 = [pm(c) for c in C]
    c1 = [pm(tuple((a + b) % 2 for a, b in zip(c, v))) for c in C]
    dual = [w for w in product([0, 1], repeat=h)
            if all(sum(a * b for a, b in zip(w, c)) % 2 == 0 for c in C)]
    odd = [w for w in dual if sum(a * b for a, b in zip(w, v)) % 2 == 1]
    d = min(sum(w) for w in odd)
    top = sum(1 for w in odd if sum(w) == d)
    pred = factorial(d - 1) * factorial(d // 2 - 1) // 2 * (2 * len(C) * top)
    b0, b1 = negcycles(h, c0, J), negcycles(h, c1, J)
    diff = [x - y for x, y in zip(b0[3:], b1[3:])]
    print(f"{name}: h = {h}, |C| = {len(C)}, d = {d}, dual words of weight d pairing oddly with v: {top}")
    print("  negative cycles of C   , lengths 3..%d:" % J, b0[3:])
    print("  negative cycles of C+v , lengths 3..%d:" % J, b1[3:])
    print("  difference:", diff, " predicted at length %d:" % (3 * d // 2), pred)
    assert diff == [0] * (3 * d // 2 - 3) + [pred]

def main():
    w = (1, 1, 1, 1, 0)
    C = [c for c in product([0, 1], repeat=5) if sum(a * b for a, b in zip(c, w)) % 2 == 0]
    case("dual {0, 11110}", 5, C, (1, 0, 0, 0, 0), 6)
    E = [c for c in product([0, 1], repeat=4) if sum(c) % 2 == 0]
    case("even-weight code (parity family)", 4, E, (1, 0, 0, 0), 6)
    gens = [(1,1,1,1,0,0,0,0),(0,0,1,1,1,1,0,0),(0,0,0,0,1,1,1,1),(1,0,1,0,1,0,1,0)]
    H = sorted({tuple(sum(k * g[i] for k, g in zip(co, gens)) % 2 for i in range(8))
                for co in product([0, 1], repeat=4)})
    case("extended Hamming [8,4,4]", 8, H, (1, 0, 0, 0, 0, 0, 0, 0), 6)
    print("OK")

if __name__ == "__main__":
    main()
