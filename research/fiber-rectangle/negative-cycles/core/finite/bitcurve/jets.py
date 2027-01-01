"""Three independent routes to the low digits. Main table data in hex."""
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Assertions must be active")
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'binaryresidue'))
from digits import jets


def parameters():
    r,d=[int(x,16) for x in (ROOT/"jet0.txt").read_text('ascii').split()]
    m=int((ROOT/"oddgerm.txt").read_text('ascii').strip(),16)
    return r,d,m


def val(x):
    assert x
    return (x&-x).bit_length()-1


if __name__=='__main__':
    from germ import residue
    from jet0 import jets0
    from oddgerm import minus
    r,d,m=parameters()
    assert max(r,d)<(1<<8256) and m<(1<<4160)
    w=jets(105,95)
    assert len(w)==105
    assert (r%32,val(d),val(w[2]))==(20,6,5)
    assert (r%65536,m%65536)==(33940,36468)
    print("v(r_0), v(r_1), v(r_2)",val(r),val(d),val(w[2]))
    for i,x in enumerate((r,d,m)):
        y=w[i] if i<2 else sum((-1)**j*c for j,c in enumerate(w))
        assert x%(1<<95)==y%(1<<95)
        print(("R(0)", "R'(0)", "R(-1)")[i],"mod 2^95",hex(x%(1<<95)))
    for b in (48,95,160):
        M=1<<b
        assert residue(b)==r%M
        assert jets0(b)==(r%M,d%M)
        assert minus(b)==m%M
        print("direct polar solve, paired Green method, shifted equation",b,"bits: OK")
