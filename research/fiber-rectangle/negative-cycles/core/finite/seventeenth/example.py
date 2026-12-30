"""Numerical locator for Fig. 2. The nonvanishing test uses integer sums."""
from spectrum import direct
import numpy as np

L,_,_,_=direct(7)
for m in (3,6,7):
    # Characteristic polynomial is the reversal of the determinant.
    v=np.roots(np.asarray(L[m],float))
    roots=sorted(x.real for x in v if abs(x.imag)<1e-8 and .8<=x.real<=1.4)
    print("m",m,"L(1)",sum(L[m]),"real roots in [0.8,1.4]",*[f"{x:.6f}" for x in roots])
