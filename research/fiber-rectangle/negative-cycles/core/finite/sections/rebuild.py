"""Rebuild the large exact certificates in a temporary directory.

Requires a C++17 compiler and GMP. The saved equation grids for H are
witnesses. Their identities are checked directly, without interpolation.
Keep both Python and C++ assertions enabled. One process runs at a time.
"""
import argparse
import os
from pathlib import Path
import shutil
from subprocess import run
import tempfile


HERE = Path(__file__).resolve().parent
STRUCTURAL = {31: 150, 41: 380, 43: 460}
PHYSICAL = {11: 32, 13: 36, 17: 48, 19: 60, 23: 90,
            29: 145, 31: 180, 41: 300, 43: 350}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cxx', default=os.environ.get('CXX', 'g++'))
    parser.add_argument('--cxxflag', action='append', default=[])
    parser.add_argument('--stage', choices=['equation','orbit','physical'], action='append')
    parser.add_argument('--prime', type=int, choices=PHYSICAL, action='append')
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit('Enable Python assertions.')
    count = 0
    with tempfile.TemporaryDirectory(prefix='ncv-sections-') as tmp:
        wd = Path(tmp)
        for name in (args.stage or ('equation','orbit','physical')):
            widths = PHYSICAL if name == 'physical' else STRUCTURAL
            primes = [p for p in widths if not args.prime or p in args.prime]
            if not primes:
                continue
            exe = wd / (name+'.exe' if os.name == 'nt' else name)
            run([args.cxx,'-O3','-std=c++17',*args.cxxflag,'-UNDEBUG',
                 str(HERE/(name+'.cpp')),'-lgmp','-o',str(exe)], check=True, cwd=wd)
            for p in primes:
                want = []
                if name == 'physical':
                    inputs = [f'surface{p}.txt']
                    want = [f'phys{p}.txt']
                else:
                    inputs = [f'hp{p}t{t}.txt' for t in (0,1)]
                    if name == 'orbit':
                        want = [f'test{p}t{t}.txt' for t in (0,1)]
                for f in inputs:
                    shutil.copyfile(HERE/f,wd/f)
                cmd = [str(exe),str(p)]
                if name != 'equation':
                    cmd.append(str(widths[p]))
                print(name,p,flush=True)
                run(cmd, check=True, cwd=wd)
                for f in want:
                    assert (HERE/f).read_bytes().split() == (wd/f).read_bytes().split(), f
                    print('matched',f,flush=True)
                count += 1
    if not count:
        parser.error('No requested prime belongs to the selected stages.')
    print('Passed',count,'large certificate checks.')


if __name__ == '__main__':
    main()
