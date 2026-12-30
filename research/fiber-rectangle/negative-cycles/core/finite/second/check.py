"""Independent finite-N marked-label recursion vs the double-zeta formula."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from decimal import Decimal as D, localcontext
from fractions import Fraction
from cumulants import series, theory
from finite_dp import extrap
import periods as f
import mpmath as mp
from math import factorial

def main(order=14):
    mp.mp.dps=58
    with localcontext() as ctx:
        ctx.prec=65
        # Compare the marked-rank recurrence with exact rationals.
        exact=series(17,order,Fraction)
        approx=series(17,order,D)
        for x,y in zip(exact,approx):
            assert abs(D(x.numerator)/x.denominator-y)<D("1e-48")
        print("N=17 fractions vs Decimal through h =",order,"PASS")
        cases=range(2,order+1,2)
        data={h:{} for h in cases}
        coeff=f.coeffs(order)
        values={h:theory(h//2)[:2] for h in cases}
        ans={h:D(mp.nstr(f.numeric(coeff[h]),48)) for h in cases}
        print("N   N^2 * ([z^h] C_N - u_a - beta_a/N), h =",*cases)
        for j in range(6,14):
            N=2**j+1
            got=series(N,order,D)
            for h in cases:
                u,beta=values[h]
                data[h][N]=N*(N*(got[h]-u)-beta)
            print(N,*[f"{data[h][N]:.12f}" for h in cases],flush=True)
        print("h   exact-expression evaluation   extrapolation   difference")
        for h,ds in data.items():
            ext=extrap(ds)
            print(h,f"{ans[h]:.18f} {ext:.18f} {ext-ans[h]:.4E}")
            assert abs(ext-ans[h])<D("1e-8")
        if order>=10:
            # Recover the double zeta by subtracting only the product part.
            d=f.s.Symbol("D_5_3")
            single=coeff[10].subs(d,0)
            assert not any(str(x).startswith("D_") for x in single.free_symbols)
            residue=(extrap(data[10])-D(mp.nstr(f.numeric(single),48)))*5/384
            print("D_5_3 from marked ranks",f"{residue:.19f}")
            print("D_5_3 direct",mp.nstr(f.double(5,3,55),21))
        print("Mean-normalized slope at order two, constant pairs")
        for h in cases:
            a=h//2
            val=(-1)**a*D(2*h)/factorial(a-1)*(ans[h]+D(h*(h+1)*(h+2))/6*theory(a+1)[0])
            print(h,f"{val:.16f}")
if __name__=="__main__":
    if not __debug__: raise RuntimeError("Run without -O")
    main(int(sys.argv[1]) if len(sys.argv)>1 else 14)

