"""Exact low-degree checks and sample residues in the fixed-M limit.

Python 3.10+, standard library only. Run python -B scales.py.
"""
from band import precompute, test
from math import comb

def fourth(N):
    # Original integer recurrence before the change of variables.
    g=[0,1]
    for m in range(2,N+1):
        g.append(-2*m*sum(comb(m-2,i-1)*g[i]*g[m-i]*(i*(m-i)+2*(2*i-m)**2)
                          for i in range(1,m)))
    f=[m**4*g[m] for m in range(1,N+1)]
    for r in range(1,N+1):
        yield r,f[0]
        f=[f[p+1]+sum(comb(p,a)*4*(r+a)*(2*(r+p+1)**2-(p-a+1)**2)*f[a]*g[p-a+1]
                       for a in range(p+1)) for p in range(N-r)]

def main():
    k=14
    data=precompute(11*128,k)
    for n,L in fourth(80):
        base,residue=test(n,data,details=True)
        # Exact comparison modulo 2^k after rescaling by the minimum cost.
        power=3*(n-1)+base
        assert power>=0
        value,remainder=divmod(n*L,1<<power)
        assert not remainder and (value-residue)%(1<<k)==0
    print("Original integer recurrence and normalized path sum agree through n=80.")
    print("Residues of 4 U_(M*2^a-1) modulo 256. Columns a=2,...,7.")
    for M in (1,3,5,7,9,11):
        row=[]
        for a in range(2,8):
            base,residue=test((M<<a)-1,data,details=True)
            assert base>=-2 and k+base+2>=8
            row.append((residue<<(base+2))%256)
        print(f"{M:2d}",*(f"{x:3d}" for x in row))
    print("Finite examples only. Stabilization is proved separately.")

if __name__ == '__main__':
    if not __debug__:raise RuntimeError("Use assertions")
    main()
