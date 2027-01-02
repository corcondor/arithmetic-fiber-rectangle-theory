"""Check the complete nonstructural tables. Use 'full' to recompute both scans."""
from pathlib import Path
from math import isqrt
from tempfile import TemporaryDirectory
import sys, os, subprocess

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / 'eighth'))
import bounds
from curvature import direct


def read():
    old=Path.cwd()
    try:
        os.chdir(here.parent / 'eighth')
        data=bounds.read()
    finally:
        os.chdir(old)
    W=[(p,r) for p,(_,w) in data.items() for r in sorted(w)]
    table=(here/'discrepancies.txt').read_text()
    vals=[tuple(map(int,s.split())) for s in table.splitlines()]
    assert [a[:2] for a in vals]==W
    assert all(0<=d<p for p,r,d in vals)
    return data, {(p,r):d for p,r,d in vals}


def main():
    if not __debug__ or sys.argv[1:] not in ([],['full']):
        sys.exit("Run python3 -B scan.py [full] with assertions")
    data,sec=read()
    n=sum(p-2 for p in data)
    zero=[pr for pr in sec if not sec[pr]]
    print('primes from 5 through 10000',len(data),'nonstructural pairs',n)
    print('first discrepancy nonzero',n-len(sec),'second first',len(sec)-len(zero))
    assert zero==[(5,3),(7,1),(13,5),(509,56)]
    for p,r in zero:
        d=direct(p,r,4*p)
        print(p,r,'four differences',*d)
        assert d[:2]==[0,0] and d[2]=={5:0,7:0,13:5,509:379}[p]
    anchors=(here/'anchors32.txt').read_text()
    pairs=[list(map(int,s.split())) for s in anchors.splitlines()]
    assert [t[0] for t in pairs]==[p for p in range(10001,32001)
        if all(p%q for q in range(2,isqrt(p)+1))]
    extra=[(p,r) for p,*v in pairs for r in v]
    assert extra==[(11423,15),(19543,15),(26489,20)]
    print('primes 10001..32000',len(pairs),'pairs',24*len(pairs))
    print('first discrepancy zero above 10000',extra)
    print('second discrepancies in that order',4760,13614,8183)
    if sys.argv[1:]:
        os.environ.setdefault('OMP_NUM_THREADS','4')
        with TemporaryDirectory() as t:
            exe=Path(t)/'scan'
            subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-march=native',
                            '-O3','-fopenmp',here/'scan.cpp','-o',exe],check=True)
            def test(rows):
                return subprocess.check_output([exe],input=''.join(f'{p} {r}\n' for p,r in rows),text=True)
            assert test(sec)==(here/'discrepancies.txt').read_text()
            assert subprocess.check_output([exe,'10001','32000'],text=True)==anchors
            assert test(extra)=='11423 15 4760\n19543 15 13614\n26489 20 8183\n'


if __name__=='__main__':
    main()
