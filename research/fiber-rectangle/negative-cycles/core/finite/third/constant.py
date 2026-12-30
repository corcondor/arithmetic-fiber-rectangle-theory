"""N-independent coefficients for the parity examples padded by constant pairs."""
from decimal import Decimal as D
from math import factorial
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from chambers import universal, single
from cumulants import theory

if __name__=="__main__":
    r=universal()
    print("h relative coefficients at orders 0,1,2,3 for constant pairs")
    for h in range(2,15,2):
        a=h//2
        u,beta,theta,phi=[r[i,h] for i in range(4)]
        rho=h*(h+1)*(h+2)//6
        k=4*(single(h)+a*single(h+1)-(a+1)*single(h+2))
        c=D((-1)**a*2*h)/factorial(a-1)
        t2=theta+rho*single(h+2)/(a+1)
        t3=phi+rho*theory(a+1)[1]+h*2**(h-1)*k
        print(h,*[f"{v*c:.20f}" for v in [u,beta,t2,t3]])

