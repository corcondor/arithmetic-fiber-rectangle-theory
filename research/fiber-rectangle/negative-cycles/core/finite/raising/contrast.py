"""Contrasting all-totally-odd coordinates with one spin cell.
This uses the same sign/scale as symbol.py.
"""
from math import comb
from flint import fmpz_poly
import importlib.util as iu
from pathlib import Path
path=Path(__file__).resolve().with_name('symbol.py')
spec=iu.spec_from_file_location('leadform',path)
op=iu.module_from_spec(spec)
spec.loader.exec_module(op)
if not __debug__:raise RuntimeError('Enable assertions.')

def strip(s):
    f,g=op.sym(op.up(s,'e'))
    v=f//4
    assert 4*v==f!=0
    z=fmpz_poly([0,1])
    c=g.compose(1+0*op.S,op.Y)
    p=fmpz_poly([int(c.to_dict().get((0,j),0)) for j in range(s)])
    assert len(c.coeffs())==sum(bool(k)for k in p.coeffs())
    assert all(i%4==0 for i in p.coeffs())
    p=p//4
    a=(4*s-2)*(s+1)**2*v
    q=-(z+2)*p+(s*(z-2)+2)*v
    def L(d):
        return int(q(d)+a*(s+1)**d)*2**s
    u=op.val(op.up(s+1,'e'),(1,)*(s+1))
    assert 4*L(0)==u*2**s
    d=2
    while (d+2)**q.degree()>(s+1)**2*d**q.degree() or sum(abs(v)*d**i for i,v in enumerate(q.coeffs()))>=abs(a)*(s+1)**d:
        d+=2
    assert all(L(j)!=0 for j in range(2,d,2))
    print('depth',s+1,'a',a,'q',list(map(int,q.coeffs())))
    print('threshold',d,'tail','+'if a>0 else '-','below',[(j,L(j))for j in range(2,d,2)],'first positive-excess value',L(2))
    return d
if __name__=='__main__':
    for s in range(4,9):strip(s)
