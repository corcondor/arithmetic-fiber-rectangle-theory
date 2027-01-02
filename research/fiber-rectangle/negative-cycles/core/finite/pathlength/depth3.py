"""Optional high-weight check via ordinary endpoints. Uses a single CPU."""
import ordinary as calc
from plan import Plan, as_word
from pathlib import Path
from math import factorial
from itertools import combinations
from functools import cache

calc.ctx.prec = 360
calc.TERMS = 136
v = (3,3,5)
def cuts(w):
    for n in range(len(w)):
        for idx in combinations(range(1,len(w)),n):
            j = (0,)+idx+(len(w),)
            yield [w[a:b] for a,b in zip(j,j[1:])]


if __name__ == '__main__':
    sel = set()
    plan = Plan()
    for split in cuts(v):
        for t in split:
            for groups in cuts(t):
                sel.add(tuple(map(sum,groups)))
    sel.add((5,3,3))
    for u in sorted(sel):
        plan.want(as_word(u))
    print("Weight 11, maximal depth 3", plan.stats(),flush=True)
    raw = calc.solve(plan,True)

    def z(t):
        return (-1)**len(t)*raw[as_word(t)]

    @cache
    def coeff(t):
        total = calc.ZERO
        for g in cuts(t):
            c = z(tuple(map(sum,g)))
            for r in g:
                c /= factorial(len(r))
            total += c
        return total

    c = calc.ZERO
    for split in cuts(v):
        x = calc.ONE
        for t in split:
            x *= coeff(t)
        c += (-1)**(len(split)+1)*x/len(split)
    old = (Path(__file__).resolve().parents[1]/'weightflow'/'onepath.txt').read_text(encoding='utf8')
    calc.print_number('zeta(5, 3, 3)',z((5,3,3)),28)
    calc.print_number('C(3,5) depth 3',c,24)
    assert 'zeta(5, 3, 3) 0.0007892098017131954287605651' in old
    assert 'C(3,5) depth 3 -0.011447265987892538632615' in old
    assert int((z((5,3,3)).real*10**28).floor().unique_fmpz())==7892098017131954287605651
    assert int(((-c.real)*10**24).floor().unique_fmpz())==11447265987892538632615
    print('Ordinary and closed calculations agree at reported precision.')
