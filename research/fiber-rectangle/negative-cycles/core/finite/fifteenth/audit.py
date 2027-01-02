"""One reconstruction of H for all CM checks. Python 3.10+, C++17."""
from pathlib import Path
from contextlib import redirect_stdout
from io import StringIO
import os, subprocess, sys, tempfile
import reflection
here=Path(__file__).resolve().parent
if not __debug__ or sys.argv[1:] not in ([],['quick']):
    raise ValueError('use python3 -B audit.py [quick]')
def compare(key,out):
    assert out==(here/(key+'.txt')).read_text(),key
    print(key,'checked',flush=True)
def check(key,method,H):
    log=StringIO()
    with redirect_stdout(log):
        method(H)
    compare(key,log.getvalue())
top=list(map(int,(here/'leading.txt').read_text().split()))
assert len(top)==10 and top[-1]==1
# The three resultants use only these ten leading coefficients.
check('reflection',reflection.check,[0]*233+top)
if not sys.argv[1:]:
    import hilbert41,obstruction
    log=StringIO()
    with redirect_stdout(log):
        H=hilbert41.polynomial(True)
    compare('hilbert41',log.getvalue())
    assert H[-10:]==top
    check('obstruction',obstruction.check,H)
    with tempfile.TemporaryDirectory() as d:
        exe=Path(d)/'dec'
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-march=native','-std=c++17',here/'decompose.cpp','-o',exe],check=True)
        lines=''.join(' '.join(map(str,[p,1]+[v%p for v in H]))+'\n' for p in (41,251,257,263,9043,32009))
        compare('decompose',subprocess.check_output([exe],input=lines,text=True))
