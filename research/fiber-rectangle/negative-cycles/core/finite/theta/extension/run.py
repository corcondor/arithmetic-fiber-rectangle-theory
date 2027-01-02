"""Recheck all proofs with a computational component."""
from pathlib import Path
import subprocess, sys, difflib
root=Path(__file__).resolve().parent
for name,src,target in [
    ('symmetry','verify','results'),
    ('moments','check','check'),
    ('moments','exceptional','exceptional'),
    ('classarith','check','check'),
    ('classarith','paired','paired'),
    ('correlations','check','check'),
    ('finite','verify','results')]:
    wd=root/name
    got=subprocess.check_output([sys.executable,'-B',src+'.py'],cwd=wd,text=True)
    expected=(wd/(target+'.txt')).read_text(encoding='utf-8')
    if got.strip()!=expected.strip():
        print(''.join(difflib.unified_diff(expected.splitlines(True),got.splitlines(True))))
        raise RuntimeError(f'Output mismatch at {name}/{src}')
    print(name+'/'+src+'.py PASS',flush=True)
