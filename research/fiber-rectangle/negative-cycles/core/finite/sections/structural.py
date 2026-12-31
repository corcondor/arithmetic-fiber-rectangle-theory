"""Least periods of the discrepancy projections. Run without -O."""
from states import (apply, certify, det, divide, lcm, pgcd, read, scalar, split)


DATA = {
    (31, 0): 15074430234418396088749777036679478360330925586643000,
    (31, 1): 802312253855851665892979137634365040167538018479500,
    (41, 0): 159198650915910348459971088118448708373944612674343813956024351409459209030770806458807200,
    (41, 1): 46220674982585971169544939250389608331235252546451153985232403359212990355267124141873690400,
    (43, 0): 411997730816070909889887245045684918208996638429348610918415156711019034792847244186651518806055297732882504654046982038131939424248260,
    (43, 1): 289795014048592250176785096091456340774124754149457073781597101754360846506833231080441322550021946710417354968524572111567381120445810,
}


def analyse(p, t):
    b, m = read(f'test{p}t{t}', p)
    c = {(41, 1): [1]*11, (43, 0): [1, 0, 0, 0, 1],
         (43, 1): [1, p-1, 1]}.get((p, t), [1])
    z = [[(v-u) % p for u, v in zip(x, y)] for x, y in zip(m, m[1:])]
    early = next((j+1, x) for j, x in enumerate(z[0]) if x)
    h = divide(divide(divide(b, [0, 1], p), [p-1, 1], p), c, p)
    n = len(h)-1
    assert h[0] and len(z[0]) >= n
    for j in range(len(c)-1):
        assert not any(apply(z[1+j:], h, p))
    d = det(z[1:], n, p)
    assert d
    sc = [scalar(h, z[1:], j, p) for j in range(2)]
    missing = [divide(h, a, p) for a in sc]
    print('p', p, 'tau', -t, 'width', len(z[0]), 'degree', len(b)-1,
          'first', early, 'loss', c, 'order', n, 'det', d)
    print('  missing in coordinates 1 and 2', missing)
    period = DATA[p, t]
    certify(h, period, p, sc[:1])
    print('  period including coordinate 1', period, 'digits', len(str(period)))
    print('  repeated', pgcd(h, [(i*x) % p for i, x in
                                  enumerate(h) if i], p))
    return h


if __name__ == '__main__':
    for p in [31, 41, 43]:
        g, h = [analyse(p, t) for t in [0, 1]]
        u, v = DATA[p, 0], DATA[p, 1]
        print('  gcd degree', len(pgcd(g, h, p))-1)
        print('  joint', lcm(u, v), 'p-part', p if lcm(u, v) % p == 0 else 1)
        print('  actual layers', u//2, v)
