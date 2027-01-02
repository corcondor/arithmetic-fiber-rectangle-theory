"""Independent retest with the complete second correction. Requires SymPy and mpmath."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'second'))
from periods import coeffs, s
from transfer import c, factor
if not __debug__:
    raise RuntimeError('Enable assert checks.')

if __name__=='__main__':
    D=s.Symbol('D_5_3')
    vals=coeffs(20)
    for h in range(2,21,2):
        observed=c(h)*vals[h].coeff(D)
        n=(h-10)//2
        expected=0 if n<0 else -64*c(h)/c(10)*factor(3,5)[n]*s.pi**(2*n)
        assert s.expand(observed-expected)==0
        print(h,observed)
    print('Matched complete row correction after applying its normalization.')
