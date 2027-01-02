"""Run from any directory with Python 3.10+, GMP headers, g++ and libgmpxx."""
from pathlib import Path
from tempfile import TemporaryDirectory
from concurrent.futures import ThreadPoolExecutor
import subprocess
import sys
if not __debug__ or sys.version_info<(3,10):
    raise SystemExit("Use Python >=3.10 with assertions enabled.")
home=Path(__file__).resolve().parent
def check(command,name):
    out=subprocess.check_output(command,cwd=home)
    if out.replace(b'\r\n',b'\n')!=(home/name).read_bytes().replace(b'\r\n',b'\n'):
        raise ValueError("mismatch: "+name)
    print(name,"OK",flush=True)
def compile_run(args):
    stem,bits,name=args
    with TemporaryDirectory() as temp:
        exe=Path(temp)/stem
        subprocess.run(['g++','-O3','-std=c++17',stem+'.cpp','-lgmpxx','-lgmp','-o',exe],
                       cwd=home,check=True)
        check([exe,str(bits)],name)
if __name__=='__main__':
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(compile_run,[('exterior',2048,'digits.json'),('primary',2051,'primary.txt')]))
    for script in ['jet_three','windows']:
        check([sys.executable,'-B',script+'.py'],script+'.txt')
    check([sys.executable,'-B','heights.py','digits.json','--verify','bases.json'],'heights.txt')
