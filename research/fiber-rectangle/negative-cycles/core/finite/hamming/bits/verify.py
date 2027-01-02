"""Re-run all finite certificates in an isolated directory and compare outputs."""
from pathlib import Path
from shutil import copy
from tempfile import TemporaryDirectory
from subprocess import run
import sys

if sys.version_info < (3, 10) or not __debug__:
    raise SystemExit("Use Python 3.10+ without -O")
base = Path(__file__).resolve().parent


def compare(name, data):
    actual = data.decode('utf-8').replace('\r\n', '\n')
    if actual != (base/name).read_text(encoding='utf-8'):
        raise AssertionError('output mismatch in '+name)


with TemporaryDirectory() as tmp:
    dest = Path(tmp)
    for p in base.glob('*.py'):
        copy(p,dest)
    for name in ['even', 'boundary', 'branches', 'low_borrows', 'pade20',
                 'swap', 'first_bit', 'rows_and_signs', 'figure', 'check']:
        r = run([sys.executable, '-B', '-X', 'utf8', name+'.py'], cwd=tmp,
                capture_output=True)
        if r.returncode:
            raise SystemExit(r.stderr.decode())
        if name=='rows_and_signs':
            compare("rows.csv",r.stdout)
            compare("signs.txt",r.stderr)
            (dest/'rows.csv').write_bytes(r.stdout)
        else:
            compare(name+'.txt',r.stdout)
            if name=='figure':
                compare('signplot.tex',(dest/'signplot.tex').read_bytes())
        print("OK", name, flush=True)
