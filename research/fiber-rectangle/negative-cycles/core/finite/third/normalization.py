"""Compare the h=4 cubic terms with Part VI, allowing for the denominator.
Run constant.py first and compare its output to constant.txt.
"""
from decimal import Decimal as D, localcontext
from pathlib import Path

root = Path(__file__).resolve().parent
def read_row(path, prefix):
    rows = [s for s in path.read_text(encoding="utf-8").splitlines() if s.startswith(prefix)]
    assert len(rows) == 1
    return list(map(D, rows[0][len(prefix):].split()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    with localcontext() as ctx:
        ctx.prec = 55
        contrast = read_row(root / "constant.txt", "4 ")
        vi = read_row(root.parent.parent / "correction.txt", "h 4 coefficients ")
        assert len(contrast) == len(vi) == 4
        z2, beta1, _, _ = read_row(root / "chambers.txt", "2 ")
        # Cauchy product with 1 + 32*z2/N^2 + 32*(z2-1)/N^3 + O(N^-4).
        raw = contrast.copy()
        raw[2] += 32 * z2 * contrast[0]
        raw[3] += 32 * (z2 * contrast[1] + beta1 * contrast[0])
        print("order  relative contrast  raw ratio  Part VI")
        for j,(c,r,v) in enumerate(zip(contrast, raw, vi)):
            print(j, f"{c:.15f}", f"{r:.15f}", v)
            assert D(f"{r:.15f}") == v
        print("All four displayed coefficients agree after rounding.")

