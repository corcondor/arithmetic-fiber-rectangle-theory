"""Finite checks of rectangle.md for the common recurrence in check.py.
Run python3 -B rectangle.py. No nonstandard packages are needed.
"""
from functools import lru_cache
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from math import factorial

ROOT = Path(__file__).resolve().parent.parent
SOURCE = ROOT / "check.py"
if not SOURCE.is_file():
    SOURCE = ROOT / "general_brackets" / "check.py"
spec = spec_from_file_location("general_brackets", SOURCE)
lib = module_from_spec(spec)
spec.loader.exec_module(lib)
LIMIT = 16


def v(n):
    return (n & -n).bit_length()-1 if n else float("inf")


@lru_cache(None)
def seq(A, B):
    raw = lib.recurrence(2*A+1, 2*B+1, LIMIT)
    scaled = []
    for j, z in enumerate(raw):
        assert v(z) >= 2*j + j//2
        scaled.append(z // 4**j)
        if j+1 in (2, 4, 8, 16):
            assert v(scaled[-1]) >= v(factorial(j))
            parity = (scaled[-1] >> v(factorial(j))) & 1
            assert parity == ((A+B if j == 1 else A*(1+B)) & 1)
    return tuple(scaled)


def rectangle(A, B, h, k):
    f00, f10 = seq(A, B), seq(A+h, B)
    f01, f11 = seq(A, B+k), seq(A+h, B+k)
    s, t = v(h), v(k)
    R, S = min(2*A-1, s), min(B, t)
    for j, (a, b, c, d) in enumerate(zip(f00, f10, f01, f11)):
        diff = a-b-c+d
        assert v(diff) >= min(2*A, s)+min(2*B, t)
        assert v(diff) >= j//2 + max(R-1, 0)+max(S-1, 0)
        if j+1 in (4, 8, 16):
            base = v(factorial(j))
            assert v(diff) >= base
            assert ((diff >> base) & 1) == ((h*k) & 1)
            if h*k % 2:
                assert v(diff) + 2*j == 3*j - v(j+1)


def check():
    for m in (2, 4, 8, 16):
        parity = [[seq(A, B)[m-1] >> v(factorial(m-1)) & 1
                   for B in (1, 2)] for A in (1, 2)]
        print("m =", m, "normalized parity =", parity)
    for A in range(1, 4):
        for B in range(1, 4):
            a, b = 2*A+1, 2*B+1
            raw = lib.recurrence(a, b, LIMIT)
            assert lib.operator(a, b, LIMIT) == raw
            for m in range(1, 6):
                assert lib.grid(a, b, m) == raw[m-1]
    print("Grid, operator and recurrence agree on the stated samples.")
    count = 0
    widths = (1, 2, 3, 4, 8, 16, 24, 32, 64)
    for A in range(1, 8):
        for B in range(1, 9):
            for h in widths:
                for k in widths:
                    rectangle(A, B, h, k)
                    count += 1
    print(count, "rectangles checked at depths 1 through", LIMIT)
    print("Both general lower bounds and the power-of-two formula PASS")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    check()
