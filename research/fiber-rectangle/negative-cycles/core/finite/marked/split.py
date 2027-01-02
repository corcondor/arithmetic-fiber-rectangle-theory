"""One extra local bit. Exact variation and Fourier intensities."""
from collections import Counter
from fractions import Fraction as R

from eigen import P, segments
from mass import components


def variation(d):
    return sum(map(abs, d.values()))


def main():
    p = P
    counts, out = components(segments())
    C, S, H = Counter(), Counter(), Counter()
    per = [Counter(), Counter()]
    per[0][0] = per[1][0] = 8
    per[0][7] = per[1][7] = 4
    nums = []
    for (r, _), val in sorted(out.items()):
        c, e = val[0][1:]
        for s, _, _ in val:
            per[(s+r) % 8 // 4][c % p] += 1
        u = sum((s+r) % 8 == 3 for s, _, _ in val)
        d = 2*u-len(val)
        nums.append((u, u-d))
        if not d:
            continue
        assert not S[c]
        S[c] = d
        C[c % p] += d
        for i in range(1, p):
            # -1 is square. Use 3 for a nonsquare unit.
            H[(c+p*i*i*(1 if e == 1 else 3)) % (p*p)] += d
    for k in range(2):
        assert sum(per[k].values()) == 80
        print("ell =", 3+4*k, "mod 8:", *(per[k][j] for j in range(p)))
    assert per[0]+per[1] == counts
    assert all(C[j] == per[0][j]-per[1][j] for j in range(p))
    print("center weights in both sublaws:", sorted(Counter(nums).items()))
    print("squared sums total, contrast, two sides and cross:",
          *(sum(f(x, y) for x, y in nums)
            for f in (lambda x, y: (x+y)**2, lambda x, y: (x-y)**2,
                      lambda x, y: x*x, lambda x, y: y*y, lambda x, y: x*y)))
    assert sum(t*t for t in S.values()) == 112
    print("primitive Fourier constants:", R(352, 160**2), R(112, 80**2))
    mixed = [abs(H[c]) for c in S if H[c]*S[c] < 0]
    assert len(S) == 52 and max(map(abs, H.values())) == 8
    assert sorted(mixed) == [2]*18+[4]*2
    print("nonzero singular weights:", len(S))
    print("opposing regular weights:", sorted(mixed))
    total = variation(H)+variation(S)
    assert total == 1688
    print("total, opposing correction numerator:", total, 2*sum(mixed))
    TV = R(total-2*sum(mixed)*R(1, 2*(p+1)), 160*p)
    print("limiting variation, equal-prior success:", TV, (1+TV)/2)
    v2 = sum(abs(H[j]+S[j]) for j in range(p*p))
    print("level 1", R(variation(C), 160))
    print("level 2", R(v2, 160*p))
    assert v2 == 1648
    n = 1  # # of square residues modulo p^0
    for k in range(3, 10):
        d = k-3
        n = 1+sum((p-1)*p**(d-2*j-1)//2 for j in range((d+1)//2))
        partial = R(total-2*sum(mixed)*R(n, p**(d+1)), 160*p)
        print("level", k, partial, "loss", TV-partial)
        if d < 3:
            assert len({x*x % p**d for x in range(p**d)}) == n


if __name__ == "__main__":
    main()
