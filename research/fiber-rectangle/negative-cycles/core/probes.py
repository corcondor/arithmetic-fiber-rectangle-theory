"""Two probes in opposite longitudinal fields, Part VIII.

Taylor coefficients are ordinary powers in t, differentiated only at output.
An independent integration by sorting all positions is used at small n.
"""
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from itertools import permutations, product
from math import factorial, prod

from soliton import PI

if not __debug__:
    raise RuntimeError("Run without -O")


def orbit(n, u, overlap, t, order=0, core_only=False):
    """Mean inverse cut product, with or without the extra two spin flips."""
    assert 0 < u <= n and 0 <= overlap <= u and 2 * u <= overlap + n
    q = u - overlap
    v = n - u - q
    new = type(t)
    zero = new(0)
    one = new(1)
    empty = (zero,) * (order + 1)
    probes = 1 if core_only else 4
    r = probes * (v + 1)
    s = r * (q + 1)
    dp = [empty] * (s * (q + 1))
    size = n if core_only else n + 2
    for i, j, k, neither in product(range(overlap + 1), range(q + 1), range(q + 1), range(v + 1)):
        m = i + j + k + neither
        for p in range(probes):
            a, b = (1, 0) if core_only else divmod(p, 2)
            step = m if core_only else m + a + b
            pos = j * s + k * r + neither * probes + p
            if not step:
                dp[pos] = (one,) + empty[1:]
                continue
            prev = [(i, dp[pos])]
            if j:
                prev.append((j, dp[pos - s]))
            if k:
                prev.append((k, dp[pos - r]))
            if neither:
                prev.append((neither, dp[pos - probes]))
            if a and not core_only:
                prev.append((1, dp[pos - 2]))
            if b:
                prev.append((1, dp[pos - 1]))
            cut = m * (n - m)
            if core_only:
                den = cut - j + k
                drift = 0
            else:
                cut += (a + b) * u + (1 - 2 * a) * (i + j) + (1 - 2 * b) * (i + k)
                drift = n * (a - b)
                den = cut - drift * t
            if step < size:
                assert den > 0
            row = []
            last = zero
            for h in range(order + 1):
                tot = sum(count * f[h] for count, f in prev)
                if step == size:
                    last = tot / size
                else:
                    last = (tot * (size - step) + drift * last) / den
                row.append(last)
            dp[pos] = tuple(row)
    if core_only:
        return dp[-1][0]
    return tuple(a * (n + 2) / (n + 1) for a in dp[-1])


def sorted_integral(n, u, overlap, t, order):
    """Use every labelled spatial order and its exponential integrals."""
    a, b = n, n + 1
    edges = [(i, j) for i in range(n) for j in range(i)]
    edges += [(a, i) for i in range(u)]
    edges += [(b, i) for i in range(u - overlap, 2 * u - overlap)]
    total = [Q(0)] * (order + 1)
    double_pole = Q(0)
    for pi in permutations(range(n + 2)):
        factors = [Q(1)]
        left = set()
        leading = Q(1)
        poles = 0
        for i in pi[:-1]:
            left.add(i)
            cut = sum((j in left) != (k in left) for j, k in edges)
            diff = (a in left) - (b in left)
            slope = Q(cut, n) - diff * t
            assert slope > 0
            part = [Q(diff**k) / slope ** (k + 1) for k in range(order + 1)]
            factors = [
                sum(w * part[k - j] for j, w in enumerate(factors[: k + 1]))
                for k in range(order + 1)
            ]
            if cut == u * diff:
                poles += 1
            else:
                leading *= Q(n, cut - u * diff)
        assert poles <= 2
        if poles == 2:
            double_pole += leading
        total = [x + y for x, y in zip(total, factors)]
    z = factorial(n) * prod(Q(n, k * (n - k)) for k in range(1, n))
    return tuple(w / z for w in total), double_pole / z


def derivatives(row):
    log = [None]
    for k in range(1, len(row)):
        lower = sum(j * log[j] * row[k - j] for j in range(1, k))
        log.append((k * row[k] - lower) / (k * row[0]))
    return tuple(factorial(k) * a for k, a in enumerate(log) if k)

def show(values):
    return " ".join(f"{z:.10f}" for z in values)


def main():
    for u, inter in ((3, 3), (3, 2), (2, 0), (2, 1), (2, 2), (4, 4)):
        n = 4
        t = Q(1, 4)
        row, pole = sorted_integral(n, u, inter, t, 5)
        assert row == orbit(n, u, inter, t, 5)
        assert pole == orbit(n, u, inter, t, core_only=True)
        assert row == tuple((-1)**i * c for i, c in enumerate(orbit(n, u, inter, -t, 5)))
        print("exact", n, u, inter, "K", row[0], "pole", pole, "720 orders matched through t^5")
    t = D(1) / 4
    alpha = D(3) / 4
    log2 = D(2).ln()
    z3 = D("1.20205690315959428539973816151144999076498629")
    z5 = D("1.03692775514336992633136548645703416805708092")
    target = (4 * log2, 8 * PI**2 / 6, 24 * z3, 192 * PI**4 / 90, 1440 * z5)
    print("common neighbours, alpha=3/4, t=1/4")
    print("n K dlog d2log d3log d4log d5log")
    for n in (4, 8, 16, 32, 64, 128, 256, 512):
        u = 3 * n // 4
        row = orbit(n, u, u, t, 5)
        deriv = derivatives(row)
        print(n, show((row[0], *deriv)))
    print("limit", show((D(4), *target)))
    assert max(abs(x / y - 1) for x, y in zip(deriv, target)) < D(".03")
    first = 4 * (PI - 2 - log2)
    cross = 16 * (PI - 1 - log2) - 7 * PI**2 / 3
    for num in (3, 2):
        gap = D(3 - num) / 4
        print("overlap", num, "/ 4")
        print("n n*(K/4-1) at t=1/4, n*(pole-1), n*(K/n^2-1) at t=alpha-1/n")
        for n in (4, 8, 16, 32, 64, 128, 256, 512, 1024):
            if num == 2 and n > 128:
                break
            u = 3 * n // 4
            inter = num * n // 4
            val = orbit(n, u, inter, t)[0]
            edge = orbit(n, u, inter, alpha - D(1) / n)[0]
            pole = orbit(n, u, inter, t, core_only=True)
            triple = (n * (val / 4 - 1), n * (pole - 1), n * (edge / n**2 - 1))
            print(n, show(triple))
        t1, t2 = first - gap * cross, gap * PI**2 / 3
        t3 = t2 + 4 * (log2 - 1)
        print("limit", show((t1, t2, t3)))
        assert abs(t1 - triple[0]) < D(".002")
        assert abs(t2 - triple[1]) < D(".025")
        assert abs(t3 - triple[2]) < D(".04")
    print("checks passed")


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 42
        main()
