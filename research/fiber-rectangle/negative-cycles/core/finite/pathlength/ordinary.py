"""Ball computation from length w, using only the two ordinary segments.

Requires python-flint. Constants at singular endpoints are solved for,
never supplied. Series tails are bounded on each segment separately.
"""
from fractions import Fraction as F
from pathlib import Path
from math import factorial
from flint import acb, arb, ctx
from plan import Plan, as_word, standard, free

if not __debug__:
    raise RuntimeError("Enable assertions.")

ctx.prec = 280
TERMS = 104
ONE = acb(1)
ZERO = acb(0)


def cover(poles):
    """Return dyadic segments with |h/(t-p)| <= 1/8 on the left."""
    def go(x,y,u,v):
        if all(64*((u-x)**2+(v-y)**2) <= (x-p)**2+y*y for p in poles):
            c = acb(arb(x.numerator)/x.denominator, arb(y.numerator)/y.denominator)
            h = acb(arb((u-x).numerator)/(u-x).denominator, arb((v-y).numerator)/(v-y).denominator)
            yield {p:h/(c-arb(p.numerator)/p.denominator) for p in poles}
            return
        r, s = (x+u)/2, (y+v)/2
        yield from go(x,y,r,s)
        yield from go(r,s,u,v)
    m = F(1,2)
    return list(go(F(0),F(0),m,m))+list(go(m,m,F(1),F(0)))


def integrate(rows, start, weights):
    """Integrate an acyclic subsystem. Coordinates indexed by topological order."""
    grid = cover(sorted({p for row in rows for p,_,_ in row}))
    level = max(weights)
    matrix = {}
    eq = []
    for i,row in enumerate(rows):
        assert sum(abs(n) for p,j,n in row)<=2*weights[i]
        assert all(weights[j] == weights[i]-1 for p,j,n in row)
        eq.append([(matrix.setdefault((p,j),len(matrix)), n) for p,j,n in row])
    for g in grid:
        # bound on |s|<=4, where t=c+h*s. Each scaled kernel is <=1/4.
        sup = [arb(0)]*(level+1)
        for w,z in zip(weights,start):
            sup[w] = (sup[w]+z.abs_upper()).upper()
        for k in range(1,level+1):
            sup[k] = (sup[k]+2*k*sup[k-1]).upper()
        errors = [acb(arb(0,b/(3*4**TERMS)),arb(0,b/(3*4**TERMS))) for b in sup]
        pairs = [(g[p],j) for p,j in matrix]
        state = start
        total = start.copy()
        d = [ZERO]*len(matrix)
        for n in range(1,TERMS+1):
            d = [q*(state[j]-z) for (q,j),z in zip(pairs,d)]
            state = [sum((d[j] if c==1 else -d[j] if c==-1 else c*d[j]
                          for j,c in row),ZERO)/n if row else ZERO for row in eq]
            total = [z+y for z,y in zip(total,state)]
        start = [z+errors[w] if row else z for z,w,row in zip(total,weights,eq)]
    return start


def motions(plan, depth, known):
    nodes, rows, weights, data = {}, [], [], []

    def visit(a,b):
        # If these lists are the same, the coordinate is constant.
        if (a,b) in nodes:
            return nodes[a,b]
        deps = [(p,visit(u,v),n) for p,u,v,n in plan.rows[a,b]]
        nodes[a,b] = j = len(rows)
        rows.append(deps)
        weights.append(len(a))
        data.append(known[a] if len(a)<depth else ZERO)
        return j

    roots = {key:visit(*key) for key in plan.rows if len(key[0])==depth and plan.rows[key]}
    if roots:
        result = integrate(rows,data,weights)
        return {u:result[i] for u,i in roots.items()}
    return {}


def solve(plan, debug=False):
    # Log 2 is also read as an ordinary integral, of dt/(1+t).
    log2 = integrate([[],[(F(-1),0,1)]],[ONE,ZERO],[0,1])[1]
    assert log2.real.overlaps(arb(2).log()) and log2.imag.contains(0)
    known = {():ONE}
    for depth in range(1,1+max(map(len,plan.values))):
        delta = motions(plan,depth,known)
        for a in sorted((k for k in plan.canon if len(k)==depth),key=free,reverse=True):
            task = plan.canon[a]
            if task is None:
                known[a] = ZERO
                continue
            j, lifts, scale, denom = task
            boundary = sum((log2**i / factorial(i)*known[a[i:]] for i in range(1,j+1)),ZERO)
            other = ZERO
            for b in lifts:
                v = standard(b)
                other += delta.get((v,b),ZERO)
                if v!=a:
                    other += known[v]
            known[a] = (boundary-scale*other)/denom
        for v in plan.values:
            if len(v) == depth and v != standard(v):
                known[v] = known[standard(v)]+delta.get((standard(v),v),ZERO)
        if debug:
            print(depth,len(delta),len(known),flush=True)
    assert all(a.imag.contains(0) for a in known.values())
    return known


def print_number(name, z, places):
    assert z.imag.contains(0)
    assert z.real.rad()<arb(10)**(-places-2) and z.imag.rad()<arb(10)**(-places-2)
    factor = 10**places
    assert not z.real.contains(0)
    n = (abs(z.real)*factor).floor().unique_fmpz()
    assert n is not None
    a = int(n) if z.real>0 else -int(n)
    s = str(abs(a)).zfill(places+1)
    print(name, ('-' if a<0 else '')+s[:-places]+'.'+s[-places:])


if __name__ == '__main__':
    plan = Plan()
    sel = [(2,),(3,),(2,1),(3,2),(5,3),(3,5),(8,)]
    for v in sel:
        plan.want(as_word(v))
    print('Canonical words, requested starts, moving pairs, edges, poles:',plan.stats(),flush=True)
    raw = solve(plan)
    z = {v:(-1)**len(v)*raw[as_word(v)] for v in sel}
    for v in sel:
        print_number("zeta"+str(v),z[v],28)
    for i in (2,3,8):
        assert z[i,].real.overlaps(arb(i).zeta())
    assert z[3,].overlaps(z[2,1])
    assert (z[3,5]+z[5,3]+z[8,]).real.overlaps(arb(5).zeta()*arb(3).zeta())
    c = (z[3,5]-z[5,3])/2
    print_number("C(3,5) depth 2", c, 24)
    previous = (Path(__file__).resolve().parents[1]/"weightflow"/"onepath.txt").read_text(encoding="utf-8")
    assert "zeta(5, 3) 0.0377076729848475440113047822" in previous
    assert int((z[5,3].real*10**28).floor().unique_fmpz()) == 377076729848475440113047822
    assert int((c.real*10**24).floor().unique_fmpz()) == 83476731990114945660592
    print('All real enclosures and external checks passed.')
