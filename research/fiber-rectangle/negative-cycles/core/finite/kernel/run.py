"""Reproduce the twenty-three sets of finite checks. Python 3.10+, SymPy."""
from pathlib import Path
import subprocess
import sys

if not __debug__:
    raise RuntimeError("Run without -O")

base=Path(__file__).resolve().parent
for name,log,args in [
        ("ordinary/verify","ordinary/output",[]),
        ("verify","verify",[]),
        ("verify_plane","plane",[]),
        ("slopes/check","slopes/check",[]),
        ("tower/check","tower/check",[]),
        ("weights/verify","weights/output",[]),
        ("weights/classify","weights/examples",["--examples"]),
        ("classify","examples",[]),
        ("dual/check","dual/check",[]),
        ("frequency/check","frequency/check",[]),
        ("layers/check","layers/check",[]),
        ("roots/check","roots/check",[]),
        ("galois/check","galois/check",[]),
        ("modres/check","modres/check",[]),
        ("symbolp/check","symbolp/check",[]),
        ("rigidity/check","rigidity/check",[]),
        ("eleven/check","eleven/check",[]),
        ("locadd/check","locadd/check",[]),
        ("pairnew/check","pairnew/check",[]),
        ("moving/check","moving/check",[]),
        ("parama/check","parama/check",[]),
        ("angles/check","angles/check",[]),
        ("tangent/check","tangent/check",[])]:
    p=base/(name+".py")
    out=subprocess.check_output([sys.executable,"-B",p.name,*args],cwd=p.parent,text=True)
    if out!=(base/(log+".txt")).read_text(encoding="utf-8"):
        raise RuntimeError("output mismatch: "+name)
    print("OK",name,flush=True)
