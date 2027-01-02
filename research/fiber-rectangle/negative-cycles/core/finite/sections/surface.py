"""A plane equation from the Hamiltonian vector field.

Generate or compare all nine surface*.txt files. The exponents in a row
are powers of Y. The row number (from zero) is the exponent of T.
Original questions by Yuta Shibahara (corcondor). Joint work with AI.
"""
from math import comb
from pathlib import Path

from flint import nmod_mpoly_ctx, nmod_poly

HERE = Path(__file__).resolve().parent


def equation(p):
    r, v, u = nmod_mpoly_ctx.get(("r","v","u"),p,"lex").gens()
    J, S = [r, v], [0]
    for k in range(p):
        S.append(sum(int(comb(k,j) % p)*J[j]*J[k-j] for j in range(k+1)))
        J.append(2*(J[k]-u*S[-1]-k*S[-2]))
    z = J[p].resultant(J[p+1],1)
    assert z and all(k == 0 for i,k,j in z.to_dict())
    terms = {(int(i),int(j)):int(c) for (i,k,j),c in z.to_dict().items()}
    l = min(i for i,j in terms)
    m = min(i-j for i,j in terms)
    assert all((i-j-m)%2 == 0 for i,j in terms)
    h = max((i-j-m)//2 for i,j in terms)
    d = max(i-l for i,j in terms)
    a = [[0]*(d+1) for _ in range(h+1)]
    for (i,j),c in terms.items():
        a[(i-j-m)//2][i-l] = c
    t = nmod_poly(a[0], p)
    c = int(t.derivative()(1))
    assert c and t.degree() == 1 and not int(t(1))
    inv = pow(c,-1,p)
    a = [[w*inv%p for w in row] for row in a]
    assert a[0] == [p-1,1]+[0]*(d-1)
    print('p',p,'degrees',h,d,'R exponent',l,'least i-j',m,'initial Y-1')
    return a


def save(p):
    a = equation(p)
    path = HERE/f'surface{p}.txt'
    txt = ''.join(' '.join(map(str,row))+'\n' for row in a)
    if path.exists():
        assert path.read_text(encoding='ascii') == txt
    else:
        path.write_text(txt,encoding='ascii',newline='\n')


if __name__ == '__main__':
    for p in (11,13,17,19,23,29,31,41,43):
        save(p)
