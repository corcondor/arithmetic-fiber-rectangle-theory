"""Compare the elliptic calculation with the eight stored resultants.

Use --rebuild to recompute every coefficient by cubic-field interpolation.
This needs a C++17 compiler in addition to Python and python-flint.
"""
import argparse
from pathlib import Path
import subprocess
import tempfile

from angular import local, PRIMES


HERE = Path(__file__).resolve().parent
TABLE = HERE.parent / 'sections'
if not TABLE.is_dir():
    TABLE = HERE

DEGREE = (553, 1019, 2496, 4216, 11619, 17280, 49131, 62926)


def first(a):
    return next((j,x) for j,x in enumerate(a) if x)


def file(p):
    return HERE/f'disc{p}.txt'


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rebuild',action='store_true')
    parser.add_argument('--cxx',default='g++')
    parser.add_argument('--cxxflag',action='append',default=[])
    args=parser.parse_args()
    print('p degreeY degreeT(res) ord(res) mark disc resultant')
    for p,e in zip(PRIMES,DEGREE):
        P = [list(map(int,row.split())) for row in
             (TABLE/f'surface{p}.txt').read_text(encoding='ascii').splitlines()]
        q = (p-1)//6
        d = p*q+1
        assert all(len(row)==d+1 and all(0<=x<p for x in row) for row in P)
        assert P[0]==[p-1,1]+[0]*(d-1)
        t,b = first([row[d] for row in P])
        assert t==q
        R = list(map(int,file(p).read_text(encoding='ascii').split()))
        assert all(0<=x<p for x in R) and len(R)==e+1 and R[e]
        r,a=first(R)
        delta=(-1)**(d*(d-1)//2)*a*pow(b,-1,p)%p
        assert (r,b,delta,a)==local(p)
        print(p,d,e,r,b,delta,a,flush=True)
    if args.rebuild:
        with tempfile.TemporaryDirectory() as tmp:
            compiler=Path(tmp)/'resultant.exe'
            subprocess.run([args.cxx,'-std=c++17','-O3',*args.cxxflag,
                            str(HERE/'resultant.cpp'),'-o',str(compiler)],check=True)
            for p in PRIMES:
                got=subprocess.check_output([str(compiler),str(p),
                        str(TABLE/f'surface{p}.txt')],text=True)
                assert got.split()==file(p).read_text(encoding='ascii').split(),p
                print('all coefficients verified at',p,flush=True)


if __name__=='__main__':
    main()
