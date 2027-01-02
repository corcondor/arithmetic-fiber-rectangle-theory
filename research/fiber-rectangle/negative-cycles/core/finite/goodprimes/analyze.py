"""Statistics of the prime-step tables through 15,000 (README.md, sections 1-3).

Python 3.10+, standard library only, assertions enabled.  Run in this directory:
    python -B analyze.py
Reads ../sixth/spectrum.txt, ../seventh/primes.txt, ../eighth/primes.txt (5 <= p <= 10,000),
primes.txt (10,001 <= p <= 15,000), the independent leading-coefficient table ../sixth/lead.txt
(p < 25,000) and, if present, twins.txt (pairs with both members good, 15,001 <= p <= 30,000).
"""
from fractions import Fraction as Q
from math import comb, exp, isqrt, log10, erfc, sqrt
from pathlib import Path

if not __debug__:
    raise SystemExit('Do not disable assertions.')

HERE = Path(__file__).resolve().parent
FIN = HERE.parent
TABLES = [FIN/'sixth/spectrum.txt', FIN/'seventh/primes.txt', FIN/'eighth/primes.txt', HERE/'primes.txt']


def isprime(n):
    return n > 1 and all(n % i for i in range(2, isqrt(n) + 1))


def read():
    rows = {}
    for path in TABLES:
        for line in path.read_text().splitlines():
            if not line.strip():
                continue
            a, b = line.split('|')
            p, g, d, h, *u = map(int, a.split())
            w = list(map(int, b.split()))
            assert p not in rows, p
            assert d == p - (p + 1)//3 and 0 < h < p and 0 <= g < p
            assert all(1 <= j <= p - 2 for j in u + w) and u == sorted(set(u)) and w == sorted(set(w))
            rows[p] = dict(gamma=g, deg=d, lead=h, U=set(u), W=set(w))
    top = max(rows)
    assert sorted(rows) == [q for q in range(5, top + 1) if isprime(q)], 'table not complete'
    lead = dict(tuple(map(int, l.split())) for l in (FIN/'sixth/lead.txt').read_text().splitlines() if l.strip())
    for p, r in rows.items():
        assert lead[p] == r['lead'], p
    return dict(sorted(rows.items())), top


def C(x, j):
    return comb(x, j) if x >= j else 0


def fisher_two_sided(a, b, c, d):
    """Fisher exact test for the 2x2 table [[a,b],[c,d]] (two-sided, sum of no-more-likely tables)."""
    r1, r2, c1 = a + b, c + d, a + c
    n = r1 + r2
    def pr(x):
        return Q(comb(r1, x)*comb(r2, c1 - x), comb(n, c1))
    obs = pr(a)
    lo, hi = max(0, c1 - r2), min(r1, c1)
    return float(sum(pr(x) for x in range(lo, hi + 1) if pr(x) <= obs))


def main():
    rows, top = read()
    ps = list(rows)
    E = {p: len(rows[p]['U'] | rows[p]['W']) for p in ps}
    good = [p for p in ps if E[p] == 0]
    print(f'complete table: {len(ps)} primes 5..{top}; leading coefficients agree with sixth/lead.txt')

    # 1. cumulative counts
    print('\n[1] cumulative counts (twin pairs need both members <= cutoff)')
    print('cutoff primes good twins both_good')
    for X in (2500, 5000, 7000, 9000, 10000, 11000, 12000, 13000, 14000, 15000):
        sel = [p for p in ps if p <= X]
        tw = [p for p in sel if p + 2 in rows and p + 2 <= X]
        bg = [p for p in tw if E[p] == 0 and E[p + 2] == 0]
        print(X, len(sel), sum(E[p] == 0 for p in sel), len(tw), len(bg))
    new = [p for p in good if p > 10000]
    print('good primes in 10,001..15,000 (%d):' % len(new), ' '.join(map(str, new)))
    tw = [(p, p + 2) for p in ps if p + 2 in rows and E[p] == 0 and E[p + 2] == 0]
    print('twin pairs with both members good:', tw)

    # 2. distribution and binomial moments
    hist = [sum(E[p] == k for p in ps) for k in range(max(E.values()) + 1)]
    print('\n[2] histogram of E_p = 0,1,...:', hist)
    inter = [(p, sorted(rows[p]['U'] & rows[p]['W'])) for p in ps if rows[p]['U'] & rows[p]['W']]
    print('U_p and W_p meet at:', inter)
    m = len(ps)
    for name, vals, lam in (('E', [E[p] for p in ps], 2), ('U', [len(rows[p]['U']) for p in ps], 1),
                            ('W', [len(rows[p]['W']) for p in ps], 1)):
        S = [sum(C(x, j) for x in vals) for j in range(1, 6)]
        line = ', '.join(f'M{j}={S[j-1]}/{m}={S[j-1]/m:.6f} (Poisson {lam**j/comb_fact(j):.6f})' for j in range(1, 6))
        print(f'{name}: empty {vals.count(0)}/{m}={vals.count(0)/m:.6f}; {line}')
    # rates
    dE = max(abs(Q(sum(C(E[p], j) for p in ps), m) - Q(2**j, comb_fact(j))) for j in range(1, 5))
    print(f'E: m^(1/5) d_m (four moments) = {m**0.2*float(dE):.6f}   threshold 0.202314')
    for name, key in (('U', 'U'), ('W', 'W')):
        vals = [len(rows[p][key]) for p in ps]
        d = max(abs(Q(sum(vals), m) - 1), abs(Q(sum(C(x, 2) for x in vals), m) - Q(1, 2)))
        print(f'{name}: m^(1/3) d_m (two moments) = {m**(1/3)*float(d):.6f}   threshold (3/4)^(2/3) = {(0.75)**(2/3):.6f}')

    # 3. residue classes modulo 6
    print('\n[3] residue classes modulo 6')
    parts = (('p <= 11000', lambda p: p <= 11000), ('11000 < p <= 15000', lambda p: 11000 < p <= 15000),
             ('all', lambda p: True))
    for label, cond in parts:
        out = []
        cls = {}
        for r in (1, 5):
            sel = [p for p in ps if cond(p) and p % 6 == r]
            n = len(sel)
            g = sum(E[p] == 0 for p in sel)
            eu = sum(len(rows[p]['U']) for p in sel)/n
            ew = sum(len(rows[p]['W']) for p in sel)/n
            u0 = sum(not rows[p]['U'] for p in sel)
            w0 = sum(not rows[p]['W'] for p in sel)
            cls[r] = (n, g, u0, w0, [len(rows[p]['W']) for p in sel])
            out.append(f'p=={r} mod 6: n={n}, good={g} ({g/n:.4f}), U empty {u0/n:.4f}, W empty {w0/n:.4f}, '
                       f'mean|U|={eu:.4f}, mean|W|={ew:.4f}')
        (n1, g1, u1, w1, W1), (n5, g5, u5, w5, W5) = cls[1], cls[5]
        pf = fisher_two_sided(g1, n1 - g1, g5, n5 - g5)
        pw = fisher_two_sided(w1, n1 - w1, w5, n5 - w5)
        m1, m5 = sum(W1)/n1, sum(W5)/n5
        v1 = sum((x - m1)**2 for x in W1)/(n1 - 1)
        v5 = sum((x - m5)**2 for x in W5)/(n5 - 1)
        z = (m1 - m5)/sqrt(v1/n1 + v5/n5)
        print(label)
        for o in out:
            print('  ' + o)
        print(f'  Fisher two-sided p (good): {pf:.4f};  Fisher p (W empty): {pw:.4f};  Welch z (mean|W|): {z:.3f}, '
              f'two-sided normal p {erfc(abs(z)/sqrt(2)):.4f}')

    # shape of the two classes over all primes (the test above does not depend on this)
    print('shape over all primes: histogram of sizes 0,1,..., mean, variance (Poisson: variance = mean)')
    print('  random: each of the p-2 points is a zero with probability 1/p, mean = average of (p-2)/p; z uses the sample variance')
    for key in ('W', 'U'):
        for r in (1, 5):
            cls = [p for p in ps if p % 6 == r]
            xs = [len(rows[p][key]) for p in cls]
            n = len(xs)
            mu = sum(xs)/n
            var = sum((x - mu)**2 for x in xs)/(n - 1)
            hist = [xs.count(k) for k in range(max(xs) + 1)]
            even = sum(x % 2 == 0 for x in xs)/n
            rnd = sum((p - 2)/p for p in cls)/n
            print(f'  |{key}_p|, p=={r} mod 6: {hist}, mean {mu:.4f}, variance {var:.4f}, even sizes {even:.4f}, '
                  f'random mean {rnd:.4f}, z {(mu - rnd)/sqrt(var/n):+.2f}')
    # exploratory (chosen after looking at the data): positions j/(p-1) in six equal bins, p >= 100
    print('  positions j/(p-1) in six equal bins (exploratory), chi-square with 5 d.f. for 100<=p<7500, 7500<p<15000, all')
    for key in ('W', 'U'):
        for r in (1, 5):
            out = []
            for lo, hi in ((100, 7500), (7500, 15000), (100, 15000)):
                bins = [0]*6
                for p in ps:
                    if lo <= p < hi and p % 6 == r:
                        for j in rows[p][key]:
                            bins[6*j//(p - 1)] += 1
                tot = sum(bins)
                out.append((bins, sum((b - tot/6)**2/(tot/6) for b in bins)))
            print(f'  {key}_p, p=={r} mod 6: ' + '; '.join(f'{c:.2f}' for _, c in out) + f'; all bins {out[2][0]}')

    # 4. finite consequences
    print('\n[4] finite consequences without distributional hypotheses')
    Qg = 1
    for p in good:
        Qg *= p
    print(f'product of the {len(good)} good primes: {len(str(Qg))} digits; a zero n needs Q | n(n+1)')
    dens = sum(log10(E[p] + 2) - log10(p) for p in ps)
    print(f'upper natural density of admissible classes: prod (E_p+2)/p = 10^{dens:.2f}')
    twins_beyond(rows, top)


def twins_beyond(rows, top):
    """Section 5: twins.txt lists the pairs with both members good in (top, 30,000]."""
    path = HERE/'twins.txt'
    if not path.exists():
        return
    lead = dict(tuple(map(int, l.split())) for l in (FIN/'sixth/lead.txt').read_text().splitlines() if l.strip())
    lo, hi = top + 1, 30000
    pairs = []
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        assert line.startswith('TWIN ')
        parts = line[5:].split('&&')
        assert len(parts) == 2
        got = []
        for part in parts:
            a, b = part.split('|')
            p, g, d, h, *u = map(int, a.split())
            assert not u and not b.split(), line          # both sets empty: a good prime
            assert isprime(p) and d == p - (p + 1)//3 and 0 < h < p and 0 <= g < p
            if p in lead:
                assert lead[p] == h, p
            got.append(p)
        assert got[1] == got[0] + 2 and lo <= got[0] and got[1] <= hi
        pairs.append(tuple(got))
    assert pairs == sorted(set(pairs))
    all_pairs = [q for q in range(lo, hi - 1) if isprime(q) and isprime(q + 2)]
    with_lead = sum(1 for a, b in pairs if a in lead and b in lead)
    print(f'\n[5] twin pairs in {lo}..{hi}: {len(all_pairs)} pairs; both members good: {len(pairs)} {pairs}')
    print(f'    leading coefficients of {with_lead} of these pairs checked against sixth/lead.txt (p < 25,000)')
    frac = sum(1 for q in rows if not rows[q]['U'] and not rows[q]['W'])/len(rows)
    mean = len(all_pairs)*frac**2
    k = len(pairs)
    pois = [exp(-mean)*mean**i/comb_fact(i) for i in range(k + 1)]
    print(f'    independent ends with the good fraction {frac:.4f} of p <= {top}: expected {mean:.2f} pairs; '
          f'Poisson P(X <= {k}) = {sum(pois):.3f}, P(X >= {k}) = {1 - sum(pois[:-1]):.3f}')


def comb_fact(j):
    f = 1
    for i in range(2, j + 1):
        f *= i
    return f


if __name__ == '__main__':
    main()
