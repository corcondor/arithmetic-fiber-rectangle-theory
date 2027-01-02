"""Is the sequence P-recursive?  Look for sum_{i<=ord} p_i(n) u_{n+i} = 0 with deg p_i <= deg,
working modulo a prime (a true recurrence gives a kernel for every prime; we use many more
equations than unknowns, so a nonzero kernel is not an accident)."""
import sys
from seq import load

P = 2 ** 61 - 1


def kernel_dim(rows, ncols):
    rows = [r[:] for r in rows]
    rank, col = 0, 0
    nr = len(rows)
    while rank < nr and col < ncols:
        piv = next((i for i in range(rank, nr) if rows[i][col] % P), None)
        if piv is None:
            col += 1
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        inv = pow(rows[rank][col], P - 2, P)
        rows[rank] = [x * inv % P for x in rows[rank]]
        for i in range(nr):
            if i != rank and rows[i][col]:
                f = rows[i][col]
                rows[i] = [(x - f * z) % P for x, z in zip(rows[i], rows[rank])]
        rank += 1
        col += 1
    return ncols - rank


def test(u, name, configs):
    um = [x.numerator * pow(x.denominator, P - 2, P) % P if hasattr(x, "numerator") else x % P for x in u]
    for order, deg in configs:
        ncols = (order + 1) * (deg + 1)
        neq = len(um) - order
        if neq < ncols + 15:
            continue
        rows = [[pow(n, e, P) * um[n + i] % P for i in range(order + 1) for e in range(deg + 1)]
                for n in range(neq)]
        print(name, "order", order, "degree", deg, "unknowns", ncols, "equations", neq,
              "kernel dimension", kernel_dim(rows, ncols), flush=True)


if __name__ == "__main__":
    d = load(int(sys.argv[1]))
    configs = [(1, 40), (2, 40), (3, 40), (4, 40), (6, 30), (8, 25), (12, 18), (20, 10)]
    test(d["L"][1:], "L_r", configs)
    test(d["y"], "y_k", configs)
    test(d["g"][1:], "g_l", configs)
