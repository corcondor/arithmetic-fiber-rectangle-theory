"""Recreate all five certificates. Run with python3 reproduce.py (Python >=3.10)."""
from pathlib import Path
import subprocess
import sys

if not __debug__ or sys.version_info < (3, 10):
    raise SystemExit("Use Python >=3.10 with assertions enabled.")
here = Path(__file__).resolve().parent
for name in ("verify", "factor", "branches", "critical", "separation"):
    got = subprocess.check_output([sys.executable, "-B", name+".py"],
                                  cwd=here, text=True)
    expected = (here/(name+".txt")).read_text(encoding="utf-8")
    if got != expected:
        raise SystemExit(f"Output differs for {name}.py")
    print(name, "OK", flush=True)
