"""Independent check of the cubic coefficient by finite marked ranks."""
import sys
from decimal import Decimal as D, localcontext
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from cumulants import series
from finite_dp import extrap
from chambers import universal

def main():
    with localcontext() as ctx:
        ctx.prec=66
        ref=universal()
        sums={h:{} for h in range(2,15,2)}
        print("N  N^3 * ([z^h] C_N - u - beta/N - theta/N^2), h =",*sums)
        for j in range(6,14):
            N=2**j+1
            finite=series(N,14,D)
            for h,ds in sums.items():
                ds[N]=N*(N*(N*(finite[h]-ref[0,h])-ref[1,h])-ref[2,h])
            print(N,*[f"{ds[N]:.13f}" for ds in sums.values()],flush=True)
        print("h  chamber phi    extrapolated phi     extrapolation minus chambers")
        for h,ds in sums.items():
            ans=extrap(ds)
            print(h,f"{ref[3,h]:.19f} {ans:.19f} {ans-ref[3,h]:.5E}")
            assert abs(ans-ref[3,h])<D("1e-9")
if __name__=='__main__':
    if not __debug__:raise RuntimeError("run without -O")
    main()

