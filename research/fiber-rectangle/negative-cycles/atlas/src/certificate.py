"""Independent consistency audit of the distributed complete-graph tables.

This checks counts, not individual isomorphisms. Use audit_collisions.cpp
to reconstruct and compare the actual signed graphs at n=12,13.
Run Python without -O; no third-party modules are required.
"""
from collections import Counter, defaultdict
from math import comb, perm
from pathlib import Path
import json
import re
import sys

from burnside import number

ROOT = Path(__file__).resolve().parent.parent / "results"
MOD = 1 << 64


def load(name):
    return (ROOT / (name + ".txt")).read_text(encoding="ascii")


def pairs(s):
    entries = [tuple(map(int, p)) for p in re.findall(r"(\d+):(\d+)", s)]
    assert len(entries) == len(dict(entries))
    return dict(entries)


def summary(text):
    match = re.search(r"\bI=(\d+) V=(\d+) M=(\d+)", text)
    assert match
    hist = pairs(re.search(r"histogram (.+)", text)[1])
    i, v, m = map(int, match.groups())
    assert i == sum(k * a for k, a in hist.items()) and v == sum(hist.values())
    assert m == max(hist) and all(k >= 1 and a >= 1 for k, a in hist.items())
    return i, v, m, hist


def scan_stats(txt):
    values = pairs(re.search(r"^b3 (.+)$", txt, re.M)[1])
    stats = re.search(r"range (\d+)\.\.(\d+) roots \d+ parents \d+ active \d+ "
                      r"rows (\d+) weighted (\d+) id-sum (\d+) signature-sum (\d+)", txt)
    lo, hi, raw, weighted, ids, signatures = map(int, stats.groups())
    assert sorted(values) == list(range(lo, hi + 1))
    assert sum(values.values()) == raw and 2*raw-values.get(143, 0) == weighted
    return values, ids, signatures


def audit_13(groups, i, hist):
    prof = load("profile13")
    full = load("histogram13")
    assert prof.startswith("divisor 1, mode 0\n")
    assert full.startswith("mode collect range 0..143 divisor 1\n")
    x, ids, sig = scan_stats(full)
    assert scan_stats(prof) == (x, ids, 0) and sorted(x) == list(range(144))
    by_b, s1, s2, keys, hits = {}, 0, 0, 0, 0
    parts = load("records13").strip().split("\n\n")
    for part in parts:
        assert " divisor 1\n" in part and "divisor 1 bits 38" in part
        rows, a, b = scan_stats(part)
        assert min(rows) == len(by_b)
        by_b.update(rows)
        s1 += a
        s2 += b
        c, h = map(int, re.search(r"repeated keys (\d+) hits (\d+)", part).groups())
        assert 2*c <= h <= sum(rows.values())
        keys += c
        hits += h
    assert (by_b, s1 % MOD, s2 % MOD) == (x, ids, sig)
    print("13 partitions", len(parts), "rows", sum(x.values()), "repeated keys", keys, "hits", hits)
    dups, total, all_hist, covered = 0, 0, Counter(), set()
    for line in full.splitlines():
        if not line.startswith("b "):
            continue
        t, raw, d, classes = map(int, re.match(
            r"b (\d+) raw (\d+) dup (\d+) I (\d+) hist ", line).groups())
        assert 0 <= t <= 143 and t not in covered and x[t] == raw == d + classes
        covered.add(t)
        w = 1 + (t < 143)
        counts = pairs(line)
        assert sum(m * n for m, n in counts.items()) == classes
        dups += w * d
        total += w * classes
        assert Counter({m: n for m, n in counts.items() if m > 1}) == groups[t]
        for m, n in counts.items():
            all_hist[m] += w * n
    assert covered == {t for t in x if x[t]}
    assert all_hist == hist and i == total == 2*sum(x.values())-x[143]-dups
    assert dups == int(re.search(r"weighted excess (\d+)", prof)[1])
    assert dups == int(re.search(r"weighted duplicates=(\d+)", full)[1])
    assert i-sum(hist.values()) == int(re.search(r"deficit=(\d+)", full)[1])


def check(n, txt, examples):
    i, v, m, hist = summary(txt)
    assert number(n) == i
    seen, counts, groups = set(), Counter(), defaultdict(Counter)
    if n >= 8:
        top = comb(n, 3)//2
        suffix = f"_{0}_{top}" if n >= 12 else ""
        bounds = tuple(perm(n, j)//(2*j) for j in range(3, n+1))
        with (ROOT / f"collisions_{n}{suffix}.txt").open(encoding="ascii") as file:
            for line in file:
                row = line.split()
                k = int(row.pop(0))
                assert k >= 2
                if n != 13:
                    assert row.pop(0) == "NCV" and row.pop(n-2) == "classes"
                a = tuple(map(int, row[:n-2]))
                ids = row[n-2:]
                assert a not in seen and len(ids) == len(set(ids)) == k
                assert all(0 <= x <= b for x, b in zip(a, bounds))
                if n >= 12:
                    assert a[0] <= top
                seen.add(a)
                groups[a[0]][k] += 1
                counts[k] += 1 + (n >= 12 and a[0] < top)
                for ex in examples:
                    if n != ex["n"]:
                        continue
                    target = tuple(ex["ncv"])
                    if n >= 12 and target[0] > top:
                        target = tuple(b-x if j % 2 else x for j, (x, b)
                                       in enumerate(zip(target, bounds), 3))
                    if a == target:
                        ex["matches"] = k
    assert counts == Counter({k: a for k, a in hist.items() if k > 1})
    if n == 13:
        audit_13(groups, i, hist)
    if n >= 12:
        audit = load(f"independent_{n}")
        w = sum(sum(k*a for k, a in z.items()) for z in groups.values())
        assert f"n {n} groups {len(seen)} representatives {w}" in audit
        assert pairs(re.search(r"weighted (.+)", audit)[1]) == counts
        assert f"colliding classes {i-hist[1]} deficit {i-v}" in audit
        assert "all within-group pairs checked" in audit
    print(f"n={n} I={i} V={v} M={m} V/I={v/i:.12f} deficit={i-v} "
          f"colliding classes={i-hist[1]} multiplicities={sorted(hist.items())}")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Do not disable assertions.")
    examples = json.loads((ROOT / "witnesses.json").read_text(encoding="utf-8"))
    for n, line in enumerate(load("census_7_11").splitlines(), 7):
        assert line.startswith(str(n) + " I=")
        check(n, line, examples)
    check(12, load("census_12"), examples)
    check(13, load("histogram13"), examples)
    for ex in examples:
        if ex["n"] <= 13:
            assert ex["matches"] >= len(ex["negative_edges"])
    print("Burnside totals, partition sums, histograms, collision logs and witness vectors agree.")
