"""Finite proof for h=4r, r>=4. Exact sparse calculations over F_5.
The retained variables are the five frequency classes of a general input.
Each test compares the complete state, not only its scalar at the unit input.
"""
from collections import defaultdict
from functools import cache
from seeds import gap_polynomials, dynkin, companion, along_A, verify_lie

p = 5
unit = (0,)*p
var = [tuple(int(i == j) for i in range(p)) for j in range(p)]


def trim(a):
    return {t: v % p for t, v in a.items() if v % p}


def freq(t):
    return sum(i*v for i, v in enumerate(t)) % p


def multiply(t, u):
    v = tuple(a+b for a,b in zip(t,u))
    if any(v[i] >= p for i in (0,2,3,4)):
        return None
    if v[1] >= p:
        v = (v[0], v[1]-p, *v[2:])
    return v


def derivative(a, i):
    out = {}
    for t,v in a.items():
        if t[i]:
            u = list(t)
            u[i] -= 1
            out[tuple(u)] = v*t[i] % p
    return out


def symbol(poly):
    """Left-normed Poisson brackets. Offset q means exponent 4*n+q."""
    answer = defaultdict(int)
    for h, c in dynkin(poly):
        u = c.numerator*pow(c.denominator, -1, p) % p
        if not u:
            continue
        q = h[0]-4
        cur = trim({var[i]: u*i**h[0] for i in range(p)})
        for l in h[1:]:
            new = defaultdict(int)
            for t,b in cur.items():
                m = freq(t)
                for i in range(p):
                    key = multiply(t, var[i])
                    if key is not None:
                        new[key] += b*i**l*(m*(l-4)-i*q)
            cur = trim(new)
            q += l-2
        for t,v in cur.items():
            answer[t] += v
    return trim(answer)


def action(F, use_K):
    """Column of ad_F for either the direct or the companion representation."""
    derivs = [derivative(F, j) for j in range(p)]
    # Images of the p input variables under the derivation D_F.
    images = [defaultdict(int) for _ in range(p)]
    for t,v in F.items():
        m = freq(t)
        if use_K:
            images[m][t] += m*v
        else:
            for i in range(p):
                key = multiply(t, var[i])
                if key is not None:
                    images[(i+m)%p][key] += (-4*m+2*i)*v
    images = [trim(a) for a in images]

    # The term multiplying a monomial of frequency n in the unknown state.
    factors = []
    for n in range(p):
        vals = defaultdict(int)
        if use_K:
            for t,v in derivs[n].items():
                vals[t] -= n*v
        else:
            for t,v in F.items():
                vals[t] += 2*(freq(t)-n)*v
            for i in range(p):
                for t,v in derivs[(n+i)%p].items():
                    key = multiply(t, var[i])
                    if key is not None:
                        vals[key] -= (-4*n+2*i)*v
        factors.append(trim(vals))

    @cache
    def column(t):
        vals = defaultdict(int)
        for j, count in enumerate(t):
            if count:
                u = list(t)
                u[j] -= 1
                for w, v in images[j].items():
                    key = multiply(u, w)
                    if key is not None:
                        vals[key] += count*v
        for w, v in factors[freq(t)].items():
            key = multiply(t, w)
            if key is not None:
                vals[key] += v
        return tuple(trim(vals).items())

    def apply(state):
        result = defaultdict(int)
        for t,v in state.items():
            for k,b in column(t):
                result[k] += v*b
        return trim(result)
    return apply


def at_unit(state):
    return sum(v for t,v in state.items() if sum(t)==t[1]) % p


def proof(use_K):
    seeds = gap_polynomials()
    A, E = seeds['A'], seeds['E']
    if use_K:
        A, E = companion(A), companion(E)
    for v in (A, E):
        verify_lie(v)
    Z = symbol(E)
    ops = {'A': action(symbol(A), use_K), 'E': action(Z, use_K)}

    def apply(word, state):
        for letter in reversed(word):
            state = ops[letter](state)
        return state

    def jump(state):
        y = defaultdict(int, apply('AE', state))
        for k,v in apply('EA', state).items():
            y[k] -= v
        return trim(y)

    exact = dict(along_A(seeds['E'], 24))
    current = Z
    for r in range(4,25):
        if use_K:
            assert ((r+1)*at_unit(current)+(4*r-2)*exact[r]) % p == 0
        else:
            assert at_unit(current) == exact[r] % p
        current = ops['A'](current)
    # Prefix, suffix, depth at n=0, output pattern for n=0,1,2,3.
    tests = [('A', 'AAAEAAAEAAAEAAA', 29, '2431')] if use_K else [
        ('A', '', 5, '4312'), ('', 'AA', 6, '2134'),
        ('', 'AAA', 7, '2323'), ('A', 'AAA', 8, '4312')]
    for left, right, start, pattern in tests:
        assert 4+(left+right).count('A')+4*(left+right).count('E') == start
        current = apply(right, Z)
        out = []
        for n in range(24):
            if n == 4:
                saved = current.copy()
            val = at_unit(apply(left, current))
            assert val == int(pattern[n%4]) != 0
            out.append(str(val))
            current = jump(current)
        assert saved == current and saved
        print('K' if use_K else 'F', start, 'prefix', left or '-', 'suffix', right or '-',
              'outputs', ''.join(out), 'full state 4=24, support', len(saved))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    proof(False)
    proof(True)
    print('All five orbits and the initial checks passed.')

