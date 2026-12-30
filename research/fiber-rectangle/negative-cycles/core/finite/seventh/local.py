"""Compare moving paths and one fixed series over several odd primes."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'sixth'))
from lift import ordinary, paths, convolution


def fixed(b, cube, mod):
    c=b.copy()
    def solve(l,r):
        if r==l+1:
            return
        m=(l+r)//2
        solve(l,m)
        a=convolution([-(i+1)*c[i]%mod for i in range(l,m)],cube[:r-l-1],mod)
        for j in range(m,r):
            c[j]=(c[j]+2*(j+2)*a[j-l-1])%mod
        solve(m,r)
    solve(0,len(b))
    return c


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    for p in (3,5,7,11,13,17,19,23,29,31):
        mod=p**3
        n=2*p**3
        b,cube=ordinary(n,mod)
        c=fixed(b,cube,mod)
        for k in (1,2):
            vals=[]
            for a in (1,2,3):
                i=k*p**a
                s=paths(i,mod,b,cube)
                assert (s-c[i-1]) % (p**a)==0
                vals.append(s)
            print('p',p,'k',k,'S mod p^3',*vals,'S mod p',*[s%p for s in vals])
    print('all 60 comparisons passed at precision p^a')


if __name__=='__main__':
    main()
