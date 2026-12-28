"""Fast consistency checks on the published NCV data. Python 3.10+ stdlib.

Run with assertions, directly from the expanded archive. Does not enumerate
K_13 again or replace the mathematical proofs. Run audit_collisions.cpp
separately to recalculate all non-singleton vectors and isomorphism tests.
"""
import argparse
from ast import literal_eval
from collections import Counter
import hashlib
import json
from itertools import product
from math import comb
from pathlib import Path
import re
import subprocess
import sys

if not __debug__:
    raise SystemExit("Run without -O or PYTHONOPTIMIZE")
from families import exceptions
from central import centers
from bipartite import burnside
from certificate import load, summary

SRC = Path(__file__).resolve().parent
HOME = SRC.parent


def files():
    manifest = HOME / "SHA256SUMS"
    if not manifest.is_file():
        raise SystemExit("SHA256SUMS missing (use --tables for a source-only check)")
    done = set()
    for row in manifest.read_text(encoding="utf-8").splitlines():
        digest, name = row.split("  ", 1)
        target = (HOME / name).resolve()
        assert target.is_relative_to(HOME) and name not in done, name
        assert hashlib.sha256(target.read_bytes()).hexdigest() == digest, name
        done.add(name)
    assert {"src/recheck.py", "reports/ncv.tex", "output/pdf/ncv.pdf",
            "results/collisions_13_0_143.txt", "compare.html", "delta.html", "output/pdf/afrt.pdf",
            "output/pdf/summary.pdf", "src/count_eight.cpp", "output/pdf/parity.pdf",
            "src/parity_table.cpp", "src/parity_rank.py", "src/parity_check.py",
            "results/parity_table.txt", "results/parity_rank.txt", "results/parity_check.txt",
            "src/parity_even.py", "results/parity_even.txt",
            "output/pdf/triangle.pdf", "reports/triangle.tex", "src/triangle_check.py",
            "src/triangle_hist.cpp", "src/residue_law.py", "results/triangle_check.txt",
            "results/triangle_hist.txt", "results/residue_law.txt"} <= done
    print("SHA-256 checked", len(done), "files")


def rows(label, count):
    for s in load(label).splitlines():
        if s and s[0].isdigit():
            x = list(map(int, s.split()))
            assert len(x) == count, (label, s)
            yield x


def hulls():
    small = list(rows("families_checked", 6))
    assert [a[0] for a in small] == list(range(4, 256))
    size = {}
    for n, v, p, y, tests, nodes in small:
        assert tests <= p <= 2*v-4 and nodes >= tests > 0
        assert y == len(list(exceptions(n)))
        size[n] = v, p
    ex = [x[0] for x in small if x[3]]
    assert (len(ex), max(ex), sum(x[3] for x in small)) == (76, 166, 82)
    assert (sum(x[4] for x in small), sum(x[5] for x in small)) == (8785, 404203295)
    ctr = list(rows("central", 5))
    assert [x[0] for x in ctr] == list(range(4, 256))
    for n, v, p, c, extra in ctr:
        assert size[n] == (v, p)
        assert c == len(list(centers(n))) and extra == small[n-4][3]
    boxes = {}
    for s in load("universal").splitlines():
        a = s.split()
        assert a[:2] == ["PASS", "256"] and int(a[4]) > 0
        pair = tuple(map(int, a[2:4]))
        assert pair not in boxes
        boxes[pair] = int(a[4])
    assert set(boxes) == {(t, u) for t in range(2, 5) for u in range(1 if t == 2 else 0, t+1)}
    assert sum(boxes.values()) == 1255401
    checks = [("fast_small", range(4, 28)), ("fast_reference", range(4, 28)),
              ("fast_middle", range(28, 129)),
              ("fast_large", [160, 200, 256, 400, 512, 1024, 2048, 4096])]
    if (HOME / "results/fast_129_512.txt").exists():
        checks.append(("fast_129_512", range(129, 513)))
    for label, ns in checks:
        data = list(rows(label, 13))
        assert [x[0] for x in data] == list(ns)
        for n, v, p, added, tests, nodes, *_ in data:
            assert size.setdefault(n, (v, p)) == (v, p)
            assert p <= 2*v-4 and 0 < tests <= nodes
    assert size[4096] == (468, 932)
    print("K4,n hulls: 252 finite sizes, 82 exceptional vertices, 11 large-n cases;",
          len(size), "sizes in all files combined")


def bipartite():
    tested = Counter()
    four = {}
    data = list(rows("bip_counts", 7))
    bound = max(x[1] for x in data)
    assert sorted(x[1] for x in data if x[0] == 3) == list(range(4, 101)) + [128, 129, 192, 193, 256, 257, 384, 385]
    for r, n, i, v, m, single, zeros in data:
        assert burnside(r, bound)[n] == i
        assert n > r and 0 <= zeros <= i-v and 1 <= single <= v <= i
        assert 2*(v-single) <= i-single <= m*(v-single)
        tested[r] += 1
        if r == 4:
            assert n not in four
            assert (m > 1) == (n == 5 or n >= 8)
            four[n] = [i, v, m, i-single]
    z = list(rows("split4", 12))
    assert [x[0] for x in z] == sorted(four)
    for n, i, v, m, p, ref, keep, near, diff, only, same, zero in z:
        assert four[n] == [i, v, m, p]
        assert ref <= keep <= near <= p and keep+only == p
        assert only <= diff <= p and same <= p and zero <= p
        assert n % 4 != 3 or not ref
    assert tested == {3: 105, 4: 44}
    print("K3,n and K4,n: Burnside counts checked for", sum(tested.values()), "sizes")
    cross = list(rows("split_norm", 10))
    proj = list(rows("bip_projection", 14))
    assert len(cross) == len(proj) == len(z)
    directions = list(rows('directions', 11))
    assert len(directions) == len(z)
    for a, b, c, d in zip(z, cross, proj, directions):
        n, i, v, m, p, ref, keep, near, diff, only, same, zero = a
        assert b[:4] == [n, i, p, keep]
        eq, ne, both, sole, rem, gen = b[4:]
        assert eq <= same and eq+ne-both == diff and both <= min(eq, ne)
        assert d[:4] == [n, i, keep, rem] and sum(d[4:9]) == sole
        assert sum(d[2:9]) == p and min(d) >= 0 and max(d[9:]) <= d[8]
        assert sole+rem == only and sole <= eq-both and rem <= ne and gen <= ne
        assert c[:2] == [n, i] and c[10:13] == [v, i-p, m]
        v0, h0, m0, e0 = 1, 0, i, i*i
        for j in range(2, 14, 4):
            w, h, maxj, energy = c[j:j+4]
            assert w >= v0 and h >= h0 and maxj <= m0 and energy <= e0
            assert energy*w >= i*i and i <= energy <= h+maxj*(i-h)
            assert (energy-i) % 2 == 0 and 2*(w-h) <= i-h <= maxj*(w-h)
            v0, h0, m0, e0 = w, h, maxj, energy
    return z, cross, proj


def small_energy():
    cases = load("near_energy").splitlines()[1:]
    assert [int(r.split()[0]) for r in cases] == list(range(1, 21))+[24, 28, 32, 40, 48, 56, 64]
    for line in cases:
        n, total, images, count, mass, maximum, square, full = map(
            int, line.replace("-", "0").split())
        assert total == (2*n+1)**3 and 0 < images <= total
        assert mass*mass <= count*square and maximum*mass >= square > 0
        assert (n <= 32) == (full > 0)
        if full:
            assert full > square and full >= total**2
        if n > 8:
            continue
        # Directly form all triples. No sorting into sign and permutation orbits.
        a = Counter((x*x+y*y+z*z, x*y*z)
                    for x,y,z in product(range(-n, n+1), repeat=3))
        assert sum(a.values()) == total and len(a) == images
        m = Counter()
        for (s, p), i in a.items():
            for (t, q), j in a.items():
                m[s-t, p-q] += i*j
        part = [k for (d, t), k in m.items() if 0 < abs(d) <= 3*n and t]
        assert (len(part), sum(part), max(part)) == (count, mass, maximum)
        assert sum(k*k for k in part) == square
        assert sum(k*k for k in m.values()) == full
    print("Fourth moments: all rows checked, cubes n=1..8 recomputed directly")


def projection():
    items = {}
    a = []
    for n in range(7, 14):
        if n <= 11:
            src = load("census_7_11").splitlines()[n-7]
        else:
            src = load("census_12" if n == 12 else "histogram13")
        i, v, m, h = summary(src)
        a.append([n, i, v, m, i-h[1]])
        items[n] = a[-1][1:] + [sum(k*comb(j, 2) for j, k in h.items())]
    w = {str(n): {"short": [], "long": []} for n in range(7, 13)}
    for s in load("prefix").splitlines()[1:]:
        ns, mode, ds, lengths, *nums = s.split()
        n, d = int(ns), int(ds)
        ls = list(map(int, lengths.split(",")))
        assert ls == (list(range(3, 3+d)) if mode == "short" else [3]+list(range(n, n-d+1, -1)))
        data = w[ns][mode]
        i, v, m, p, pairs = map(int, nums)
        assert len(data)+1 == d and i == items[n][0] and p//2 <= i-v <= p
        assert 2*(i-v) >= p and 2*pairs >= p and (m == 1) == (p == 0)
        if data:
            _, ov, om, op, ox = data[-1]
            assert v >= ov and m <= om and p <= op and pairs <= ox
        data.append([i, v, m, p, pairs])
    for ns, choices in w.items():
        for d in choices.values():
            assert len(d) == int(ns)-2 and d[-1] == items[int(ns)]
    print("K7..12: checked 90 projections and all terminal multiplicities")
    return a, w


def extra_bounds():
    from flat import prefixes, forest_checks, check
    from tail_steps import bounds, calc, selfcheck
    prefixes()
    forest_checks()
    check(5, 4, True)
    selfcheck()
    rows = (HOME / "results" / "tail_steps.txt").read_text(encoding="utf-8")
    lines = rows.split("entropy_log2")[1].strip().splitlines()
    assert len(lines) == 15
    scores = {}
    for line in lines:
        n, k, old, refined, entropy = map(int, line.split())
        assert 0 <= old <= refined <= entropy
        assert (n, k) not in scores
        scores[n, k] = entropy
        if n <= 1024:
            assert bounds(n, k, list(calc(n, k))) == (old, refined, entropy)
    assert [scores[key] for key in [(1024, 26), (2048, 46), (4096, 81)]] == [4688, 28131, 127863]
    print("Moment spacings, entropy bounds through 1024, Fourier trees and a full mark check passed.")


def more_tables():
    delta = (HOME/"delta.html").read_text(encoding="utf8")
    js = re.search(r"const series=(\[.*\]);", delta)
    assert js
    lines = load("phase_check").split("m 5 representatives ")[1].splitlines()[2:17]
    hist = {k: [prefix, pairs] for k, one, prefix, top, pairs
            in (map(int, row.split()) for row in lines)}
    assert len(hist)==15
    assert json.loads(js[1]) == [[i, *hist[i]] for i in [5,6,7,9,15,17]]
    assert all(hist[i]==hist[i-1] for i in [4,5,8,10,11,12,13,14,16])
    sets = re.search(r"const tri=(\[.*?\]),quad=(\[.*?\]),",delta)
    assert sets
    tri,quad = [json.loads(s) for s in sets.groups()]
    sides = [(0,1),(1,2),(2,3),(3,0),(0,2),(1,3)]
    masks = [x for x in range(1,64) if all(sum((x>>k)&1 for k,e in enumerate(sides)
                                                  if i in e)%2==0 for i in range(4))]
    assert sorted(tri+quad)==masks and len(tri)==4 and len(quad)==3
    assert all(x.bit_count()==3 for x in tri)
    def sign(c,x):return (-1)**((c&x).bit_count())
    for c in masks:
        for d in masks:
            assert sum(sign(c,x)*sign(d,x) for x in range(64))==64*(c==d)
        for i,group in enumerate((tri,quad),3):
            assert sum(-2*sign(c,x)*sum(sign(d,x)<0 for d in group)
                       for x in range(64))==64*(c.bit_count()==i)
    assert "graphs 12346 PF 12166 pairs 182 max 3 PF+cycles 12342 pairs 4 max 2" in load("count_eight")
    assert load("count_eight").strip().endswith("PASS")
    assert "order 8 colours 1 unique 12346 ties 182 ordinary-different 182 mixed 0 equal-b3 4" in load("coarse_ports")
    assert "length 20 dimension 64 b difference divided by q^3 6370099200 direct" in load("theta")
    assert all(load(n).strip().endswith("PASS") for n in ("layered","theta","phase_check"))
    print("All 49 cycle pairings, the coordinate formula, the 176-class series and small graph tables agree.")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tables", action="store_true", help="skip manifest check")
    ap.add_argument("--witnesses", action="store_true", help="also run all trace calculations")
    opt = ap.parse_args()
    if not opt.tables:
        files()
    more_tables()
    hulls()
    b, cross, four = bipartite()
    small_energy()
    a, w = projection()
    chart = (HOME/"compare.html").read_text(encoding="utf-8")
    found = re.search(r"const \{v,a,bip,parts,cross,four\}=\s*(\{.*\});\n", chart)
    data = load("matched_three").splitlines()
    assert data[-1] == "PASS" and len(data) == 21
    parts = []
    for off in range(0, 20, 5):
        def arr(i):
            return list(map(int, re.findall(r"\d+", data[off+i])))
        row = arr(0)
        m = len(row)//2
        p, q = row[:m], row[m:]
        vtx, edges, rank = arr(1)[:3]
        assert vtx == sum(row) + 17*m and edges == 2*sum(row)+16*m
        assert edges - vtx + 1 == rank
        lens = arr(2)
        assert lens[:3] == [4, 20, 10*m]
        expected, outer = 2, 1
        for u, z in zip(p, q):
            expected *= (u+1)*(z+1)//2
            outer *= 1+u*z
        assert lens[3:] == [sum(comb(x, 2) for x in row),
                            sum(x*y for x, y in zip(p, q)), outer]
        I, V, one, M = arr(3)
        h = dict(literal_eval(data[off+4][5:]))
        assert I == expected == sum(k*t for k, t in h.items())
        assert sum(h.values()) == V and one == h.get(1, 0) and M == max(h)
        parts.append([p, q, [vtx, edges, rank], lens, I, V, one, M,
                      [h.get(k, 0) for k in range(1, M+1)]])
        if len(parts) % 2 == 0:
            assert parts[-2][2:5] == parts[-1][2:5] and parts[-2][5] != V
    assert found and json.loads(found[1]) == {"v": w, "a": a, "bip": b, "parts": parts,
                                              "cross": cross, "four": four}
    print("The figure embeds the exact complete, projected, bipartite and three-length tables.")
    fam = re.search(r"const fam=(\[.*\]);\n", chart)
    chosen = []
    for line in load("equal_rows").splitlines():
        t = line.split()
        chosen.append([t[0],int(t[1])]+list(map(int,t[5:9])))
    assert fam and json.loads(fam[1])==chosen and len(chosen)==35
    ort = re.search(r"const ort=(\[.*\]);\n", chart)
    sel = {12,24,36,48,60,72,96,144,192,240,384,768,1536}
    order = []
    for label, name in (("ortho","orthogonal"), ("pair","one_pair")):
        for line in load(name).splitlines()[1:]:
            n,k,I,V,J = map(int,line.split()[:5])
            if n in sel and (label=="ortho" or k==4):
                order.append([label,n,I,V,J])
    assert ort and json.loads(ort[1])==order and len(order)==26
    print("Orthogonal and one-pair series in the figure checked.")
    print("All four conditional series checked.")
    sys.stdout.flush()
    subprocess.run([sys.executable, "-B", str(SRC/"certificate.py")], check=True)
    extra_bounds()
    subprocess.run([sys.executable, "-B", str(SRC/"circles.py"), "--quick"], check=True)
    subprocess.run([sys.executable, "-B", str(SRC/"equal_rows_check.py"), "--quick"], check=True)
    for name in ("orthogonal_check", "one_pair_check", "pair_union_check", "sphere_check", "phase", "tubes", "window", "gain", "markers", "marked_cuts", "local_verify", "local_check", "primary", "totals_check", "tags", "distance", "matching", "triples", "eighth", "prdir", "card_witness", "reflect_check", "ports_response", "excess_check", "nine", "proximity_check", "plane_response_check", "exterior_test", "spectrum_check", "reflection_check", "reflection_lattice", "critical", "exchange_check", "circuit_check", "mixed", "phase_check", "theta", "layered", "lines16", "parity_check", "parity_even", "triangle_check", "residue_law"):
        subprocess.run([sys.executable, "-B", str(SRC/(name+".py")), "--quick"], check=True)
    subprocess.run([sys.executable, "-B", str(SRC/"matched_two.py"), "--quick"], check=True)
    subprocess.run([sys.executable, "-B", str(SRC/"directions_check.py")], check=True)
    subprocess.run([sys.executable, "-B", str(SRC/"power_four.py")], check=True)
    subprocess.run([sys.executable, "-B", str(SRC/"power_geometry.py")], check=True)
    subprocess.run([sys.executable, "-B", str(SRC/"ncv_spacing.py")], check=True)
    subprocess.run([sys.executable, "-B", str(SRC/"ncv_lattice.py"), "--quick"], check=True)
    if opt.witnesses:
        subprocess.run([sys.executable, "-B", str(SRC/"verify_witnesses.py"), "--all"], check=True)
    print("PASS")


if __name__ == "__main__":
    main()
